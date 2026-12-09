"""Compare rounding with one refinement sweep on the full published circuit.

Usage: python strip_window_full.py SOURCE.py PROBS.tar.bz2 > strip_window_full.json
"""
import argparse
import json
import os
import sys
from pathlib import Path

from strip_full import CAP, guarded_worker, run

WORK_CAP = 48
WINDOW = 8


def evolve(args, groups, moments):
    from strip_window import evolve_windows

    strip, windows = evolve_windows(groups, moments, CAP, WORK_CAP, WINDOW, args.sweeps)
    return strip, dict(evolution_inter_strip_bond_cap=WORK_CAP, retained_inter_strip_bond_cap=CAP,
                       window_moments=WINDOW, sweeps_per_window=args.sweeps, windows=windows)


def compare_runs(direct, windows):
    filename = "strip_gate_pairs_full.json"
    archive = json.loads(Path(__file__).with_name(filename).read_text())
    baseline, = (row for row in archive if row["schedule"] == "by-cut" and
                 row["evolution_inter_strip_bond_cap"] == CAP)
    runs = [baseline, direct, *windows]
    for row in runs:
        for key in ("source_sha256", "qubits", "moments", "one_wire_gates", "two_wire_gates",
                    "kernel", "schedule", "groups_zero_based_q0_first", "readout_inter_strip_bond_cap"):
            if row[key] != baseline[key]:
                raise ValueError(f"mismatched circuit or solver setting: {key}")
        for key in ("reference_archive_sha256", "open_wires_zero_based_q0_first", "other_wires_fixed_to"):
            if row["published_slice"][key] != baseline["published_slice"][key]:
                raise ValueError(f"mismatched published slice: {key}")
        row["provenance"] = "measured in this comparison"
        row["method"] = "window" if "windows" in row else "direct"
    baseline["provenance"] = f"reused from {filename}"
    return runs


def single_thread_env():
    env = os.environ.copy()
    for name in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env[name] = "1"
    return env


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("archive", type=Path)
    worker = parser.add_mutually_exclusive_group()
    worker.add_argument("--sweeps", type=int, choices=(0, 1), help=argparse.SUPPRESS)
    worker.add_argument("--direct", action="store_true", help=argparse.SUPPRESS)
    parser.set_defaults(kernel="reduced", schedule="by-cut", evolution_cap=WORK_CAP,
                        adaptive_bonds=False, sampling_budget_seconds=0)
    args = parser.parse_args()
    if args.sweeps is not None:
        report = run(args, evolve=evolve)
    elif args.direct:
        report = run(args)
    else:
        env = single_thread_env()
        cmd = [sys.executable, __file__, str(args.source), str(args.archive)]
        windows = [guarded_worker([*cmd, "--sweeps", str(sweeps)], env) for sweeps in (0, 1)]
        direct = guarded_worker([*cmd, "--direct"], env)
        report = compare_runs(direct, windows)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
