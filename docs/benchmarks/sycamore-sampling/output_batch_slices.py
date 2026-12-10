"""Evaluate a batch or a fixed Cirq word using a saved, sliced scalar plan."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time


def worker(args):
    import cotengra as ct
    import numpy as np

    from amplitude_slicing import EDITOR, peak_rss_mib, tree_info
    from output_batch_control import form
    from output_root import root_for_outputs
    from pair_fusion import prepare, refine_for_writes
    from restore_cuts import TENSOR_LIMIT

    start = time.monotonic()
    tree = refine_for_writes(prepare(args.step, 0)[0], 64)
    if args.source:
        from next_amplitude_cirq import source_tensors

        rows, arrays, _ = source_tensors(args.source, args.step, output_word=args.word)
        if [list(map(ct.get_symbol, row)) for row in rows] != list(tree.inputs):
            raise ValueError("Reference inputs do not match the saved network")
        scalar = 1
    else:
        circuit = json.loads(EDITOR.read_text())
        rows, free, arrays, scalar = form(circuit, args.step, args.word, args.wires)
        tree = root_for_outputs(tree, rows, free, TENSOR_LIMIT)
    if tree is None or 16 * tree.peak_size() > TENSOR_LIMIT:
        raise ValueError("Tree exceeds the tensor budget")
    setup = time.monotonic() - start
    start = time.monotonic()
    contributions = []
    for i in range(tree.nslices):
        values = tree.contract_slice(arrays, i, backend="numpy", autojit=False)
        contributions.append(scalar * np.ravel(values))
    values = [
        [math.fsum(c.real for c in terms), math.fsum(c.imag for c in terms)]
        for terms in zip(*contributions, strict=True)
    ]
    return dict(
        source="published-cirq" if args.source else "editor",
        source_sha256=hashlib.sha256((args.source or EDITOR).read_bytes()).hexdigest(),
        step=args.step,
        wires=args.wires,
        word=args.word,
        plan=tree_info(tree),
        amplitudes=values,
        setup_seconds=setup,
        numeric_seconds=time.monotonic() - start,
        worker_peak_mib=peak_rss_mib(),
    )


def guarded(args):
    import psutil

    start = time.monotonic()
    env = dict(
        os.environ,
        VECLIB_MAXIMUM_THREADS=str(args.threads),
        OPENBLAS_NUM_THREADS=str(args.threads),
        OMP_NUM_THREADS=str(args.threads),
        MKL_NUM_THREADS=str(args.threads),
    )
    parent = psutil.Process()
    peak = 0
    with subprocess.Popen(
        [sys.executable, __file__, *sys.argv[1:], "--worker"],
        stdout=subprocess.PIPE,
        text=True,
        env=env,
    ) as child:
        process = psutil.Process(child.pid)
        try:
            while child.poll() is None:
                try:
                    peak = max(
                        peak, parent.memory_info().rss + process.memory_info().rss
                    )
                except psutil.NoSuchProcess:
                    break
                if peak >= 4 * 2**30:
                    raise MemoryError(
                        "Combined controller and worker RSS exceeded 4 GiB"
                    )
                time.sleep(0.05)
            output, _ = child.communicate()
            if child.returncode:
                raise RuntimeError(
                    f"Numerical worker exited with code {child.returncode}"
                )
        finally:
            if child.poll() is None:
                child.kill()
                child.wait()
    return {
        **json.loads(output),
        "wall_seconds": time.monotonic() - start,
        "combined_polled_rss_mib": peak / 2**20,
        "threads": args.threads,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", type=int, choices=(45,), default=45)
    parser.add_argument("--word", type=int, default=0)
    parser.add_argument("--threads", type=int, choices=(1, 2, 4, 8), default=1)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--wires", type=int, nargs="+")
    mode.add_argument("--source", type=Path)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.wires and sorted(set(args.wires)) != args.wires:
        parser.error("Specify output wires in ascending order without duplicates")
    print(json.dumps(worker(args) if args.worker else guarded(args), allow_nan=False))
