"""Compare gate and whole-path updates on the pinned 53-wire circuit.

Run: python strip_path_full.py SOURCE.py PROBS.tar.bz2 > strip_path_full.json
Each worker evolves all 81 moments and scores the same published 21-open-wire slice.
"""
import argparse
import json
import sys
from pathlib import Path

from strip_full import CAP, guarded_worker, run
from strip_window_full import single_thread_env


def evolve(args, groups, moments):
    from strip_path import evolve_paths

    state, stats = evolve_paths(groups, moments, CAP, grouped_gates=args.worker == "component-gates")
    return state, {"path_application": stats}


def collect(baseline, path, component_gates):
    for row in (path, component_gates):
        for key in ("source_sha256", "qubits", "moments", "one_wire_gates", "two_wire_gates",
                    "groups_zero_based_q0_first", "readout_inter_strip_bond_cap",
                    "evolution_inter_strip_bond_cap", "thread_env", "worker_rss_limit_bytes"):
            if row[key] != baseline[key]:
                raise ValueError(f"worker settings differ for {key}")
        for key in ("reference_archive_sha256", "open_wires_zero_based_q0_first",
                    "other_wires_fixed_to", "configurations_checked", "reference_mass"):
            if row["published_slice"][key] != baseline["published_slice"][key]:
                raise ValueError(f"reference slice differs for {key}")
        if row["path_application"]["gates"] != row["one_wire_gates"] + row["two_wire_gates"]:
            raise ValueError("path application gate count differs from source")
    return {"runs": [baseline, component_gates, path],
            "score_scope": "Conditional on 32 published fixed bits being zero. "
                           "The remaining 21 bits are enumerated. Unrestricted XEB is unknown."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("archive", type=Path)
    methods = ("gate", "path", "component-gates")
    parser.add_argument("--worker", choices=methods, help=argparse.SUPPRESS)
    parser.set_defaults(evolution_cap=CAP, adaptive_bonds=False, sampling_budget_seconds=0)
    args = parser.parse_args()
    if args.worker in ("path", "component-gates"):
        args.kernel = "whole-path MPO" if args.worker == "path" else "reduced"
        args.schedule = "component"
        report = run(args, evolve=evolve)
    elif args.worker == "gate":
        args.kernel, args.schedule = "reduced", "by-cut"
        report = run(args)
    else:
        cmd = [sys.executable, __file__, str(args.source), str(args.archive), "--worker"]
        env = single_thread_env()
        report = collect(*(guarded_worker([*cmd, method], env) for method in methods))
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
