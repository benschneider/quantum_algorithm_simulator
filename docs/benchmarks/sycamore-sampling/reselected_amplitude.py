"""Evaluate a recut scalar network in a guarded process and journal completed slices."""

import argparse
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter, sleep

import cotengra as ct
import numpy as np
import psutil

from amplitude_slicing import EDITOR, network, peak_rss_mib, tree_info
from pair_fusion import prepare, refine_for_writes
from restore_cuts import RSS_LIMIT, TENSOR_LIMIT, score


def reselect(original):
    tree = original.unslice_all()
    best = None
    for stage in range(21):
        tree.subtree_reconfigure_(
            subtree_size=8,
            maxiter=64,
            minimize="combo-64",
            select="random",
            weight_what="size",
            seed=61 + stage,
        )
        size = 16 * tree.peak_size()
        if size <= TENSOR_LIMIT and (best is None or score(tree) < score(best)):
            best = tree.copy()
        if size < 96 << 20:
            break
        tree.slice_(target_slices=2, seed=61 + stage, max_repeats=8)
    if best is None:
        raise ValueError("No tree met the tensor budget")
    return best


def read_prefix(path, header, *, writer=None):
    rows = []
    with path.open("rb") as f:
        line = f.readline()
        if json.loads(line) != header:
            raise ValueError("Journal and plan disagree")
        while True:
            start = f.tell()
            row_bytes = f.readline()
            if not row_bytes:
                break
            try:
                row = json.loads(row_bytes)
            except json.JSONDecodeError:
                # A killed writer can leave an unfinished last record. Only a
                # locked writer can discard it after verifying the whole prefix.
                if writer is None or row_bytes.endswith(b"\n"):
                    raise
                writer.truncate(start)
                break
            if row["slice"] != len(rows) or len(rows) >= header["slices"]:
                raise ValueError("Invalid slice sequence")
            if len(row["amp"]) != 2 or not all(map(math.isfinite, row["amp"])):
                raise ValueError("Invalid complex amplitude in journal")
            rows.append(row)
            line = row_bytes
        if writer is not None and not line.endswith(b"\n"):
            writer.write("\n")
            writer.flush()
    return rows


def load_plan(original, path):
    saved = json.loads(path.read_text())
    tree = ct.ContractionTree.from_path(
        original.inputs, original.output, original.size_dict, ssa_path=saved["path"]
    )
    for edge in saved["cuts"]:
        tree.remove_ind_(edge)
    if 16 * tree.peak_size() > TENSOR_LIMIT:
        raise ValueError("Saved contraction exceeds the live tensor budget")
    return tree


def check_source_boundary(depth, labels, source_arrays, source_phases):
    circuit = json.loads(EDITOR.read_bytes())
    inputs, arrays, scalar = network(circuit, depth)
    if inputs != labels or scalar != 1:
        raise ValueError("Source tensor labels or boundary scalar differ")
    error = max(
        np.max(np.abs(a - b)).item() for a, b in zip(arrays, source_arrays, strict=True)
    )
    phases = []
    for step, cirq_phase in enumerate(source_phases, depth + 1):
        step_inputs, step_arrays, phase = network(circuit, step)
        if inputs != step_inputs or not all(
            np.array_equal(a, b) for a, b in zip(arrays, step_arrays, strict=True)
        ):
            raise ValueError(f"Step {step} changed the all-zero contraction")
        phases.append(
            dict(
                depth=step,
                phase=[phase.real, phase.imag],
                cirq_phase=[cirq_phase.real, cirq_phase.imag],
                difference=abs(phase - cirq_phase),
            )
        )
    if error > 1e-13 or any(p["difference"] > 1e-13 for p in phases):
        raise ValueError("Cirq tensor or phase disagreement")
    return dict(
        depth=depth, tensor_count=len(arrays), max_entry_error=error, layers=phases
    )


def evaluate(args):
    if args.depth in (53, 57):
        from slice_cache_plan import tree_and_arrays

        if args.plan is None:
            raise ValueError("An explicit plan is required at this depth")
        tree, arrays, scalar = tree_and_arrays(args.depth, plan_path=args.plan)
    else:
        original, _, arrays, scalar, _ = prepare(args.depth, 0)
        tree = load_plan(original, args.plan) if args.plan else reselect(original)
    if tree.peak_size() * 16 > TENSOR_LIMIT:
        raise ValueError("Saved contraction exceeds the live tensor budget")
    if args.reference:
        from next_amplitude_cirq import source_tensors

        labels, arrays, phases = source_tensors(args.reference, args.depth)
        controls = check_source_boundary(args.depth, labels, arrays, phases)
        print(json.dumps(dict(boundary_control=controls)), flush=True)
        refined = refine_for_writes(tree, 16)
        if refined.peak_size() * 16 <= TENSOR_LIMIT:
            tree = refined
    fingerprint = json.dumps(
        [tree.get_ssa_path(), list(tree.sliced_inds)], separators=(",", ":")
    ).encode()
    header = dict(
        sha256=hashlib.sha256(EDITOR.read_bytes()).hexdigest(),
        depth=args.depth,
        plan_hash=hashlib.sha256(fingerprint).hexdigest(),
        slices=tree.nslices,
        source="published-cirq" if args.reference else "editor",
    )
    print(json.dumps(dict(**header, plan=tree_info(tree))), flush=True)
    through = tree.nslices if args.through_slices is None else args.through_slices
    if not 0 <= through <= tree.nslices:
        raise ValueError("Prefix length is outside the plan")
    if args.indices and (len(set(args.indices)) != len(args.indices)
                         or any(not 0 <= i < tree.nslices for i in args.indices)):
        raise ValueError("Invalid or duplicate slice index")
    # Take the journal lock before reading progress. A second writer may have
    # opened the same file between setup and execution.
    with args.journal.open("a+") as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError("Another worker is using this journal") from error
        f.seek(0, os.SEEK_END)
        if f.tell():
            rows = read_prefix(args.journal, header, writer=f)
        else:
            print(json.dumps(header), file=f, flush=True)
            rows = []
        if args.indices and rows:
            raise ValueError("Use a fresh journal for individual verification slices")
        indices = args.indices or range(len(rows), through)
        for i in indices:
            start = perf_counter()
            z = scalar * complex(
                tree.contract_slice(arrays, i, backend="numpy", autojit=False)
            )
            row = dict(
                slice=i,
                amp=[z.real, z.imag],
                seconds=perf_counter() - start,
                rss_mib=peak_rss_mib(),
            )
            if not all(map(math.isfinite, row["amp"])):
                raise ValueError("Invalid amplitude")
            print(json.dumps(row), file=f, flush=True)
            rows.append(row)
    if not args.indices:
        if len(rows) < tree.nslices:
            print(json.dumps(dict(completed_slices=len(rows), total_slices=tree.nslices)), flush=True)
            return
        real, imag = (math.fsum(r["amp"][j] for r in rows) for j in (0, 1))
        print(
            json.dumps(
                dict(
                    amplitude=[real, imag],
                    numerical_seconds=math.fsum(r["seconds"] for r in rows),
                    peak_rss_mib=max(r["rss_mib"] for r in rows),
                    probability=abs(complex(real, imag)) ** 2,
                )
            ),
            flush=True,
        )


def monitor(args):
    env = dict(
        os.environ,
        VECLIB_MAXIMUM_THREADS=str(args.threads),
        OPENBLAS_NUM_THREADS=str(args.threads),
        OMP_NUM_THREADS=str(args.threads),
        MKL_NUM_THREADS=str(args.threads),
    )
    p = subprocess.Popen([sys.executable, __file__, *sys.argv[1:], "--worker"], env=env)
    parent = psutil.Process()
    worker = psutil.Process(p.pid)
    peak = 0
    start = perf_counter()
    try:
        while p.poll() is None:
            try:
                current = parent.memory_info().rss + worker.memory_info().rss
            except psutil.NoSuchProcess:
                break
            peak = max(peak, current)
            if current >= RSS_LIMIT:
                raise MemoryError("Controller and worker RSS exceeded 4 GiB")
            sleep(0.05)
        if p.wait():
            raise RuntimeError("Worker exited before completion")
        print(
            json.dumps(
                dict(
                    wall_seconds=perf_counter() - start,
                    combined_polled_rss_mib=peak / (1 << 20),
                )
            ),
            flush=True,
        )
    finally:
        if p.poll() is None:
            p.kill()
        p.wait()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("depth", type=int, choices=(45, 49, 53, 57))
    parser.add_argument("journal", type=Path)
    parser.add_argument("--threads", type=int, choices=(1, 2, 4, 8), default=2)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--indices", type=int, nargs="+")
    selection.add_argument("--through-slices", type=int,
                           help="stop once the journal contains at least this many contiguous slices")
    parser.add_argument("--reference", type=Path)
    parser.add_argument(
        "--plan", type=Path, help="Replay a saved contraction path and cut list"
    )
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.depth in (53, 57) and args.plan is None:
        parser.error("--plan is required for this depth")
    if args.worker:
        evaluate(args)
    else:
        monitor(args)
