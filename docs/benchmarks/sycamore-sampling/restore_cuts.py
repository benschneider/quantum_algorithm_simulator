"""Compare equivalent partial amplitudes while putting cut indices back in a tree."""

import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter, sleep

import psutil

from amplitude_slicing import peak_rss_mib, tree_info
from pair_fusion import prepare, refine_for_writes

MIB = 1 << 20
RSS_LIMIT = 4096 * MIB
TENSOR_LIMIT = 1050 * MIB
WRITE_WEIGHT = 64


def score(tree):
    return tree.contraction_cost() + WRITE_WEIGHT * tree.total_write()


def restore_plans(base, tensor_limit, *, reorder=False):
    plans = [base]
    while True:
        current = plans[-1]
        best = current
        for edge, info in current.sliced_inds.items():
            if not info.inner or info.project is not None:
                continue
            trial = current.restore_ind(edge)
            candidates = [trial]
            if reorder:
                candidates.append(
                    trial.subtree_reconfigure(
                        minimize=f"combo-{WRITE_WEIGHT}",
                        subtree_size=7,
                        maxiter=96,
                        select="random",
                        weight_what="size",
                        seed=311,
                    )
                )
            for candidate in candidates:
                if 16 * candidate.peak_size() <= tensor_limit and score(
                    candidate
                ) < score(best):
                    best = candidate
        if best is current:
            return plans
        plans.append(best)


def slice_ids(tree, fixed):
    """Enumerate assignments in cotengra's mixed-radix order."""
    if not fixed.keys() <= tree.sliced_inds.keys():
        raise ValueError("group fixes an index that is not sliced")
    ids = [0]
    for edge, info in tree.sliced_inds.items():
        if info.project is not None:
            if edge in fixed and fixed[edge] != info.project:
                return []
            continue
        if edge in fixed and not 0 <= fixed[edge] < info.size:
            raise ValueError("slice coordinate is out of range")
        digits = [fixed[edge]] if edge in fixed else range(info.size)
        ids = [i * info.size + j for i in ids for j in digits]
    return ids


def worker(depth, level, groups, reorder, source=None):
    start = perf_counter()
    original, _, arrays, scalar, _ = prepare(depth, 4 * MIB)
    plans = restore_plans(
        refine_for_writes(original, WRITE_WEIGHT), TENSOR_LIMIT, reorder=reorder
    )
    largest = plans[-1]
    tree = plans[level]
    if source is not None:
        # A separate tensor construction and contraction order, keeping the
        # finest slice labels so each result represents the same partial sum.
        import cotengra as ct
        from next_amplitude_cirq import source_tensors

        labels, arrays, _ = source_tensors(source, depth)
        assert [list(map(ct.get_symbol, row)) for row in labels] == list(
            original.inputs
        )
        assert scalar == 1 and level == 0
        tree = refine_for_writes(original, 16)
    records = []
    setup = perf_counter() - start
    for group in groups:
        if not 0 <= group < largest.nslices:
            raise ValueError(f"invalid group {group} of {largest.nslices}")
        key = largest.slice_key(group)
        indices = slice_ids(tree, key)
        assert len(indices) == tree.nslices // largest.nslices
        start = perf_counter()
        values = [
            complex(tree.contract_slice(arrays, i, backend="numpy", autojit=False))
            for i in indices
        ]
        z = scalar * complex(
            math.fsum(x.real for x in values), math.fsum(x.imag for x in values)
        )
        records.append(
            dict(
                group=group,
                slices=indices,
                amplitude=[z.real, z.imag],
                seconds=perf_counter() - start,
            )
        )
    return dict(
        depth=depth,
        level=level,
        reorder=reorder,
        reference=source is not None,
        worker_setup_s=setup,
        plan=tree_info(tree),
        written_bytes=int(tree.total_write()) * 16,
        group_count=largest.nslices,
        groups=records,
        peak_rss_mib=peak_rss_mib(),
    )


def guarded(depth, level, groups, reorder, source=None, threads=1):
    env = dict(
        os.environ,
        VECLIB_MAXIMUM_THREADS=str(threads),
        OPENBLAS_NUM_THREADS=str(threads),
        OMP_NUM_THREADS=str(threads),
        MKL_NUM_THREADS=str(threads),
    )
    p = subprocess.Popen(
        [
            sys.executable,
            __file__,
            str(depth),
            *(["--reorder"] if reorder else []),
            *(["--reference", str(source)] if source is not None else []),
            "--worker",
            str(level),
            "--groups",
            *map(str, groups),
        ],
        stdout=subprocess.PIPE,
        text=True,
        env=env,
    )
    try:
        monitor = psutil.Process(p.pid)
        while p.poll() is None:
            try:
                if monitor.memory_info().rss >= RSS_LIMIT:
                    p.kill()
                    return dict(depth=depth, level=level, status="rss_limit")
            except psutil.NoSuchProcess:
                break
            sleep(0.025)
        out = p.communicate()[0]
        if p.returncode:
            raise RuntimeError(f"Worker exited with status {p.returncode}")
        result = json.loads(out)
        result["blas_thread_limit"] = threads
        assert result["peak_rss_mib"] < RSS_LIMIT / MIB
        return result
    finally:
        if p.poll() is None:
            p.kill()
        p.wait()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("depth", type=int, choices=[45, 49])
    p.add_argument(
        "--reorder",
        action="store_true",
        help="locally optimize each candidate restoration",
    )
    p.add_argument(
        "--reference",
        type=Path,
        help="verify matching groups using the pinned Cirq source",
    )
    p.add_argument(
        "--threads",
        type=int,
        choices=(1, 2, 4, 8),
        default=1,
        help="BLAS thread limit per numerical worker",
    )
    p.add_argument("--worker", type=int)
    p.add_argument("--groups", type=int, nargs="+")
    args = p.parse_args()
    if args.worker is not None:
        print(
            json.dumps(
                worker(
                    args.depth, args.worker, args.groups, args.reorder, args.reference
                )
            )
        )
    else:
        base = refine_for_writes(prepare(args.depth, 4 * MIB)[0], WRITE_WEIGHT)
        plans = restore_plans(base, TENSOR_LIMIT, reorder=args.reorder)
        n = plans[-1].nslices
        groups = args.groups or sorted({0, (n - 1) // 2, n - 1})
        reference = None
        if args.reference:
            record = guarded(
                args.depth, 0, groups, args.reorder, args.reference, args.threads
            )
            reference = [complex(*r["amplitude"]) for r in record["groups"]]
            print(json.dumps(record), flush=True)
        for level in range(len(plans)):
            result = guarded(
                args.depth, level, groups, args.reorder, threads=args.threads
            )
            if "groups" in result:
                values = [complex(*r["amplitude"]) for r in result["groups"]]
                if reference is None:
                    reference = values
                error = max(
                    (abs(z - r) for z, r in zip(values, reference, strict=True)),
                    default=0,
                )
                result["max_abs_error"] = error
                assert all(
                    abs(z - r) <= 1e-12 * abs(r) + 1e-22
                    for z, r in zip(values, reference, strict=True)
                )
            print(json.dumps(result), flush=True)
