"""Measure the same complex amplitude contributions in separate RAM-guarded workers."""

import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic, sleep


def probe_indices(order, total, count):
    """Visit a run at each end of the traversal to exercise hit and key changes."""
    count = min(count, total)
    order = iter(order)
    first = (count + 1) // 2
    yield from itertools.islice(order, first)
    yield from itertools.islice(order, total - count, None)


def worker(args):
    from amplitude_slicing import EDITOR, peak_rss_mib
    from slice_cache_eval import evaluate
    from slice_cache_plan import select, slice_order, tree_and_arrays

    tree, arrays, scalar = tree_and_arrays(args.depth, args.plan53, plan_path=args.plan)
    if args.common_cuts:
        extra = json.loads(args.common_cuts.read_text())["cuts"]
        for axis in extra:
            if axis not in tree.sliced_inds:
                tree.remove_ind_(axis)
    candidate = select(tree)
    order = iter(slice_order(tree, candidate.keys)) if candidate else iter(range(tree.nslices))
    if args.common_cuts:
        # Seed both orders with identical assignments of every original cut;
        # contractions otherwise produce partial sums over different paths.
        import random
        if args.group is not None or args.method != "fresh":
            raise ValueError("Common-cut controls require fresh contraction")
        rng = random.Random(311)
        ids = [0, tree.nslices - 1] + rng.sample(range(1, tree.nslices - 1), 2)
    elif args.spread:
        size = min(tree.nslices, args.count)
        ids = [i * (tree.nslices - 1) // max(1, size - 1) for i in range(size)]
    elif args.group is None:
        ids = list(probe_indices(order, tree.nslices, args.count))
    else:
        if candidate is None or not 0 <= args.group < candidate.visits:
            raise ValueError("Group outside the selected cache plan")
        size = tree.nslices // candidate.visits
        ids = list(itertools.islice(order, size * args.group, size * (args.group + 1)))
    reference_reordered = False
    if args.reference:
        from next_amplitude_cirq import source_tensors
        import cotengra as ct

        labels, arrays, _ = source_tensors(args.reference, args.depth)
        assert [tuple(map(ct.get_symbol, t)) for t in labels] == list(map(tuple, tree.inputs))
        assert scalar == 1  # all three selected prefixes end in mixing layers
        if args.method != "fresh":
            raise ValueError("Use fresh contraction for the independent reference")
        # Keep slice labels and values, but let the independent reference use
        # a different contraction order if it fits the same tensor allowance.
        from pair_fusion import refine_for_writes
        from restore_cuts import TENSOR_LIMIT
        other = refine_for_writes(tree, 16)
        assert list(other.sliced_inds) == list(tree.sliced_inds)
        if other.peak_size() * 16 <= TENSOR_LIMIT:
            reference_reordered = tree.get_ssa_path() != other.get_ssa_path()
            tree = other
    node = candidate.node if candidate and args.method == "reuse" else None
    start = monotonic()
    if args.tile_mib:
        if args.method != "fresh" or args.reference:
            raise ValueError("Tiled measurements require the fresh editor network")
        from tiled_contraction import implementation
        kernel = implementation(args.tile_mib << 20)
        values = [tree.contract_slice(arrays, i, backend="numpy", autojit=False,
                                      implementation=kernel) for i in ids]
        hits = 0
    else:
        values, hits = evaluate(tree, arrays, node, ids)
    seconds = monotonic() - start
    parts = [complex(v) * scalar for v in values]
    if not all(math.isfinite(z.real) and math.isfinite(z.imag) for z in parts):
        raise ValueError("Non-finite slice contribution")
    result = dict(depth=args.depth, method=args.method, source="cirq" if args.reference else "editor",
                  sha256=hashlib.sha256(EDITOR.read_bytes()).hexdigest(), total_slices=tree.nslices,
                  slice_ids=ids, contributions=[[z.real, z.imag] for z in parts], hits=hits,
                  seconds=seconds, worker_peak_mib=peak_rss_mib())
    if args.tile_mib:
        result["tile_mib"] = args.tile_mib
    if args.spread:
        result["spread"] = True
    if args.common_cuts:
        result["cut_assignments"] = [tree.slice_key(i) for i in ids]
    if args.reference:
        result["reference_reordered"] = reference_reordered
    if args.group is not None:
        result["group"] = args.group
        result["group_sum"] = [math.fsum(z.real for z in parts), math.fsum(z.imag for z in parts)]
    if len(ids) == tree.nslices:
        assert len(set(ids)) == tree.nslices
        result["amplitude"] = [math.fsum(z.real for z in parts), math.fsum(z.imag for z in parts)]
    return result


def guarded(args, worker_path=__file__):
    import psutil

    env = dict(os.environ)
    for var in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        env[var] = str(args.threads)
    with subprocess.Popen([sys.executable, worker_path, *sys.argv[1:], "--worker"],
                          env=env, stdout=subprocess.PIPE, text=True) as p:
        child = psutil.Process(p.pid)
        parent = psutil.Process()
        start = monotonic()
        peak = 0
        try:
            while p.poll() is None:
                try:
                    peak = max(peak, child.memory_info().rss + parent.memory_info().rss)
                except psutil.NoSuchProcess:
                    break
                if peak >= 4 << 30 or monotonic() - start > args.timeout:
                    raise RuntimeError(f"Guard stopped worker after {monotonic()-start:.1f}s at {peak/(1<<20):.1f} MiB")
                sleep(.025)
            out, _ = p.communicate()
            if p.returncode:
                raise RuntimeError(f"Worker exited with status {p.returncode}")
            result = json.loads(out)
            if result["worker_peak_mib"] >= 4096:
                raise MemoryError("Worker high-water mark crossed 4 GiB")
            result["sampled_combined_peak_mib"] = peak / (1 << 20)
            result["blas_thread_limit"] = args.threads
            return result
        finally:
            if p.poll() is None:
                p.kill()
            p.wait()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("depth", type=int, choices=(45, 49, 53, 57))
    p.add_argument("method", choices=("fresh", "reuse"))
    p.add_argument("--count", type=int, default=4)
    samples = p.add_mutually_exclusive_group()
    samples.add_argument("--group", type=int, help="evaluate every slice for this cache key")
    samples.add_argument("--spread", action="store_true", help="evenly spaced original slice IDs")
    p.add_argument("--plan", type=Path, help="saved order for this prefix")
    p.add_argument("--plan53", type=Path, help=argparse.SUPPRESS)
    p.add_argument("--reference", type=Path)
    samples.add_argument("--common-cuts", type=Path, help="fix the union of this and the active plan’s cuts")
    p.add_argument("--tile-mib", type=int, choices=(1, 4, 16), help="limit large operand packs")
    p.add_argument("--threads", type=int, default=1, help="maximum BLAS worker threads")
    p.add_argument("--timeout", type=float, default=180)
    p.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.count <= 0 or args.timeout <= 0 or args.threads <= 0:
        p.error("count, timeout and threads must be positive")
    print(json.dumps(worker(args) if args.worker else guarded(args)))
