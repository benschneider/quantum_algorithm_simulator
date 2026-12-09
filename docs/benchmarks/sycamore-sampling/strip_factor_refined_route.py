"""Measure one variational sweep after each eligible direct factor projection."""
import argparse
import json
from pathlib import Path
import sys

from layout_factor_project import project_factors
from layout_factor_refine import refine_factors
from strip_factor_route import run_patch
from strip_full import CAP, guarded_worker, run
from strip_moving import evolve_moving, regroup
from strip_moving_full import concentration_scores
from strip_window_full import single_thread_env


def convert(incoming, target, cap):
    direct = project_factors(incoming, target, cap)
    if direct is None:
        state, info = regroup(incoming, target, cap)
        return state, dict(method="wire exchanges", **info)
    projected, info = direct
    refined = refine_factors(incoming, projected)
    if refined is None:
        return projected, dict(method="factor projection", refinement="workspace limit", **info)
    state, sweep = refined
    return state, dict(method="refined factor projection", sweep=sweep, **info)


def evolve(groups, moments, cap):
    state, info = evolve_moving(groups, moments, cap, return_to_columns=False, regroup_fn=convert)
    if info["gates"] != sum(map(len, moments)):
        raise ValueError("source gate count mismatch")
    return state, info


def evolve_full(args, groups, moments):
    state, info = evolve(groups, moments, CAP)
    return state, dict(moving_orientation=info)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--ideal-24", type=Path)
    p.add_argument("--worker", choices=(12, 20, 24, 53), type=int, help=argparse.SUPPRESS)
    p.set_defaults(kernel="reduced", schedule="factor-refined-native", evolution_cap=CAP,
                   adaptive_bonds=False, sampling_budget_seconds=0)
    args = p.parse_args()
    if args.worker == 53:
        result = run(args, evolve=evolve_full, score_fn=concentration_scores)
        for key in ("cross_strip_splits", "truncations_above_1e_14", "max_single_split_discarded_weight"):
            result.pop(key)
    elif args.worker:
        cap = 64 if args.worker == 12 else CAP
        result = run_patch(args.source, args.worker, args.ideal_24, cap, evolve_fn=evolve)
        result["method"] = "factor-refined-native"
    else:
        base = [sys.executable, __file__, str(args.source), str(args.archive)]
        if args.ideal_24:
            base += ["--ideal-24", str(args.ideal_24)]
        rows = [guarded_worker([*base, "--worker", str(n)], single_thread_env()) for n in (12,20,24,53)]
        direct_file = Path(__file__).with_name("strip_factor_route.json")
        direct = json.loads(direct_file.read_text())["runs"]
        for old, new in zip(direct, rows, strict=True):
            keys = ["source_sha256", "qubits", "moments"]
            if new["qubits"] == 53:
                keys += ["groups_zero_based_q0_first", "one_wire_gates", "two_wire_gates", "worker_rss_limit_bytes"]
                for key in ("configurations_checked", "reference_mass", "reference_archive_sha256"):
                    if new["published_slice"][key] != old["published_slice"][key]:
                        raise ValueError(f"slice reference differs: {key}")
            else:
                keys += ["cap", "gates", "outputs_scored", "origin_wire_order", "reference_sha256"]
            for key in keys:
                if old[key] != new[key]:
                    raise ValueError(f"baseline differs: {key}")
        result = dict(runs=rows, direct_baseline=direct_file.name,
                      exchange_baselines=["strip_moving_patch_native.json", "strip_moving_full.json"])
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
