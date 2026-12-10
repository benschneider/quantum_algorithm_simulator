"""Time the actual NumPy operations inside each cotengra contraction of a slice."""

import argparse
from collections import Counter
from importlib import import_module
import json
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

from slice_cache_bench import guarded


def profile(tree, arrays, index):
    import numpy as np

    contract = import_module("cotengra.contract")
    steps = iter(contract.extract_contractions(tree))
    rows = []
    active = {}
    original_do = contract.do

    def measure_op(name, *args, **kwargs):
        start = perf_counter()
        value = original_do(name, *args, **kwargs)
        elapsed = perf_counter() - start
        active["ops"][name] += elapsed
        if name == "reshape" and not np.may_share_memory(args[0], value):
            active["copy_bytes"] += value.nbytes
        if name == "matmul":
            active["matrix_shapes"] = [args[0].shape, args[1].shape]
        return value

    def wrap(fn):
        def measured(*args):
            out, _, right, dot, _, _ = next(steps)
            active.clear()
            active.update(merge=out, kind="dot" if dot else ("einsum" if right is not None else "unary"),
                          ops=Counter(), copy_bytes=0)
            start = perf_counter()
            value = fn(*args)
            active["seconds"] = perf_counter() - start
            active["output_bytes"] = value.nbytes
            rows.append(active.copy())
            return value

        return measured

    start = perf_counter()
    with patch.object(contract, "do", measure_op):
        value = tree.contract_slice(arrays, index, backend="numpy", autojit=False,
                                    implementation=(wrap(contract.einsum), wrap(contract.tensordot)))
    elapsed = perf_counter() - start
    if next(steps, None) is not None:
        raise ValueError("Contractor did not traverse the complete plan")
    return complex(value), elapsed, rows


def worker(args):
    from amplitude_slicing import peak_rss_mib
    from slice_cache_plan import tree_and_arrays

    tree, arrays, factor = tree_and_arrays(args.depth, plan_path=args.plan)
    z, seconds, rows = profile(tree, arrays, args.index)
    z *= factor
    times = Counter()
    for row in rows:
        times.update(row["ops"])
    check = factor * complex(tree.contract_slice(arrays, args.index, implementation="cotengra",
                                                backend="numpy", autojit=False))
    if z != check:
        raise ValueError(f"Profiled slice differs from the standard contractor by {abs(z-check)}")
    if args.details:
        args.details.write_text(json.dumps(rows) + "\n")
    return dict(depth=args.depth, index=args.index, seconds=seconds,
                contribution=[z.real, z.imag], merge_count=len(rows),
                operation_seconds=dict(times), reshape_copy_bytes=sum(r["copy_bytes"] for r in rows),
                largest=sorted(rows, key=lambda r: -r["seconds"])[:8], worker_peak_mib=peak_rss_mib())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("depth", type=int)
    p.add_argument("--plan", required=True, type=Path)
    p.add_argument("--index", type=int, default=0)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--timeout", type=float, default=100)
    p.add_argument("--details", type=Path, help="save per-merge timings")
    p.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = p.parse_args()
    print(json.dumps(worker(args) if args.worker else guarded(args, worker_path=__file__)))
