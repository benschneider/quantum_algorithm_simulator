"""Measure moving cuts against fixed column MPS on independently enumerable patches.

Run python strip_moving_patch.py SOURCE.py --cap 32 [--ideal-24 PATH.npy].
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


STANDARD_METHODS = ("fixed", "moving", "fixed-rows-returned", "fixed-rows-native")
METHODS = (*STANDARD_METHODS, "moving-native")


def run_worker(source, columns, cap, method, ideal_24, swap_cap):
    import cirq
    import numpy as np
    from depth_reference import DIGEST
    from strip_mps import StripMPS
    from strip_width import geometry, score
    from strip_window_exact import IDEAL_24_SHA256, check_norm

    wires, groups, order, _, moments = geometry(source, columns, "columns")
    if method in ("moving", "moving-native", "fixed-rows-returned"):
        from strip_moving import evolve_moving

    native_rows = method == "fixed-rows-native"
    if native_rows:
        groups = [sorted((q for q in order if q.row == row), key=lambda q: q.col)
                  for row in sorted({q.row for q in order})]
    start = time.perf_counter()
    if method in ("fixed", "fixed-rows-native"):
        model = StripMPS(groups, cap)
        model.evolve(moments, schedule="by-cut")
        diagnostics = dict(crossing_splits=model.splits, truncations=model.truncations)
    else:
        model, diagnostics = evolve_moving(groups, moments, cap, fixed_rows=method == "fixed-rows-returned",
                                           return_to_columns=method != "moving-native", swap_cap=swap_cap)
    evolution = time.perf_counter() - start
    evolution_peak = peak_rss()
    ranks = [site.shape[-1] for site in model.a[:-1]]
    if method != "moving-native" and model.groups != list(map(tuple, groups)):
        raise ValueError("returned state has the wrong wire groups")
    score_order = [q for group in model.groups for q in group]
    if sorted(score_order) != sorted(order) or model.center != 0 or max(ranks) > cap:
        raise ValueError("returned state violates width, canonical center or retained rank")

    # Construct or open the independent target only after the complete evolution.
    ideal_digest = None
    if columns == 6 and ideal_24:
        with ideal_24.open("rb") as stream:
            ideal_digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if ideal_digest != IDEAL_24_SHA256:
            raise ValueError("cached 24-wire Cirq reference has the wrong digest")
        ideal = np.load(ideal_24, mmap_mode="r")
        if order != score_order:
            axes = [order.index(q) for q in score_order]
            ideal = ideal.reshape((2,) * len(order)).transpose(axes).reshape(-1)
    else:
        ideal = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            moments, qubit_order=score_order).final_state_vector
    if ideal.shape != (1 << len(order),):
        raise ValueError("input and scoring widths differ")
    check_norm(ideal)
    scores = score(ideal, model.a)
    if columns == 3 and ((method == "fixed" and cap >= 16) or (cap >= 64 and (swap_cap or cap) >= 64)) and scores["max_abs_amplitude_error"] > 2e-12:
        raise AssertionError("untruncated three-column control disagrees with Cirq")
    peak = peak_rss()
    if peak > LIMIT:
        raise MemoryError("worker peak RSS exceeded 4 GiB")
    return dict(method=method, qubits=len(order), source_sha256=DIGEST, columns=columns,
                origin_wire_order=[wires.index(q) for q in score_order], moments=len(moments),
                gates=sum(1 for _ in moments.all_operations()), cap=cap,
                retained_bonds=ranks, retained_bytes=model.storage_bytes,
                evolution_seconds=evolution, evolution_peak_bytes=evolution_peak,
                peak_through_scoring_bytes=peak, outputs_scored=ideal.size,
                reference_sha256=ideal_digest, score=scores, diagnostics=diagnostics)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--cap", type=int, default=32)
    parser.add_argument("--columns", type=int, nargs="+", choices=(3, 5, 6), default=(3, 5, 6))
    parser.add_argument("--ideal-24", type=Path)
    parser.add_argument("--swap-cap", type=int)
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=STANDARD_METHODS)
    parser.add_argument("--worker", choices=METHODS, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.cap < 1:
        parser.error("cap must be positive")
    if args.worker:
        if len(args.columns) != 1:
            parser.error("one width per worker")
        report = run_worker(args.source, args.columns[0], args.cap, args.worker, args.ideal_24, args.swap_cap)
    else:
        cmd = [sys.executable, __file__, str(args.source), "--cap", str(args.cap)]
        if args.swap_cap is not None:
            cmd += ["--swap-cap", str(args.swap_cap)]
        if args.ideal_24:
            cmd += ["--ideal-24", str(args.ideal_24)]
        rows = []
        for n in args.columns:
            for method in args.methods:
                row = guarded_worker([*cmd, "--columns", str(n), "--worker", method], single_thread_env())
                rows.append(row)
        report = dict(architecture=platform.machine(), blas_threads=1, rss_limit_bytes=LIMIT,
                      gate_reference="independent Cirq complex128", runs=rows)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
