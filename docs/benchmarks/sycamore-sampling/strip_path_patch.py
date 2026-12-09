"""Compare whole-path and gate updates on fully enumerable Sycamore patches.

Usage: python strip_path_patch.py SOURCE.py [--ideal-24 PATH.npy] > strip_path_patch.json
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import sys
import time

from strip_full import LIMIT, guarded_worker, peak_rss
from strip_window_full import single_thread_env


METHODS = ("by-cut", "component-gates", "whole-path")


def run_worker(source, columns, cap, method, ideal_24):
    import cirq
    import numpy as np
    from depth_reference import DIGEST
    from strip_mps import StripMPS
    from strip_path import evolve_paths
    from strip_width import geometry, score
    from strip_window_exact import IDEAL_24_SHA256, check_norm

    wires, groups, order, _, moments = geometry(source, columns, "columns")
    start = time.perf_counter()
    if method == "by-cut":
        model = StripMPS(groups, cap)
        model.evolve(moments, schedule="by-cut")
        stats = {}
    else:
        model, stats = evolve_paths(groups, moments, cap, grouped_gates=method == "component-gates")
    duration = time.perf_counter() - start
    evolution_peak = peak_rss()
    bonds = [tensor.shape[-1] for tensor in model.a[:-1]]
    if max(bonds) > cap:
        raise AssertionError(f"retained bonds {bonds} exceed cap {cap}")

    # Only now use the independently simulated target; never expose it during evolution.
    reference_digest = None
    if columns == 6 and ideal_24 is not None:
        with ideal_24.open("rb") as handle:
            reference_digest = hashlib.file_digest(handle, "sha256").hexdigest()
        if reference_digest != IDEAL_24_SHA256:
            raise ValueError("cached six-column Cirq reference digest mismatch")
        ideal = np.load(ideal_24, mmap_mode="r")
    else:
        ideal = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            moments, qubit_order=order).final_state_vector
    if ideal.shape != (1 << len(order),):
        raise ValueError("incorrect number of amplitudes for patch")
    check_norm(ideal)
    result = score(ideal, model.a)
    if columns == 3 and result["max_abs_amplitude_error"] > 2e-12:
        raise AssertionError(f"uncapped control disagrees with Cirq: {result}")
    peak = peak_rss()
    if peak > LIMIT:
        raise MemoryError("worker peak exceeded 4 GiB")
    return dict(source_sha256=DIGEST, method=method, qubits=len(order), columns=columns, moments=len(moments),
                gates=sum(1 for _ in moments.all_operations()),
                origin_wire_order=[wires.index(wire) for wire in order], retained_cap=cap,
                retained_bonds=bonds, retained_bytes=model.storage_bytes, outputs_scored=ideal.size,
                evolution_seconds=duration, evolution_peak_bytes=evolution_peak,
                peak_through_scoring_bytes=peak, exact_reference_file_sha256=reference_digest,
                score=result, diagnostics=stats)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--ideal-24", type=Path)
    p.add_argument("--cap", type=int, default=32)
    p.add_argument("--columns", type=int, nargs="+", choices=(3, 5, 6), default=(3, 5, 6))
    p.add_argument("--method", choices=METHODS, help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.cap < 16 and 3 in args.columns:
        p.error("the 12-wire untruncated control requires cap >= 16")
    if args.method:
        if len(args.columns) != 1:
            p.error("a worker accepts only one width")
        result = run_worker(args.source, args.columns[0], args.cap, args.method, args.ideal_24)
    else:
        cmd = [sys.executable, __file__, str(args.source), "--cap", str(args.cap)]
        if args.ideal_24:
            cmd.extend(("--ideal-24", str(args.ideal_24)))
        env = single_thread_env()
        rows = [guarded_worker([*cmd, "--columns", str(n), "--method", method], env)
                for n in args.columns for method in METHODS]
        result = dict(architecture=platform.machine(), blas_threads=1,
                      rss_limit_bytes=LIMIT, gate_reference="Cirq complex128",
                      score_domain="full patch probability distribution", runs=rows)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
