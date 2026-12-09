"""Measure the state-aware strip selector on the full 53-wire source circuit."""
import argparse
import json
from pathlib import Path
import sys

from strip_full import CAP, guarded_worker, run
from strip_moving_full import concentration_scores
from strip_window_full import single_thread_env


def evolve(args, groups, moments):
    if args.worker == "fixed":
        from strip_mps import StripMPS
        state = StripMPS(groups, CAP)
        start = 0
        for end in args.window_ends:
            if not start < end <= len(moments):
                raise ValueError("invalid fixed-control window")
            state.evolve(moments[start:end], schedule="by-cut")
            start = end
        if start != len(moments):
            raise ValueError("incomplete fixed-control coverage")
        return state, {}
    from strip_select import evolve_select

    state, decisions = evolve_select(groups, moments, CAP, lookahead=args.merged, factor_prune=args.merged)
    return state, {"selection": decisions}


def compare(selected, windowed):
    prior = Path(__file__).with_name("strip_moving_full.json")
    baselines = [row for row in json.loads(prior.read_text())["runs"]
                 if row["schedule"] in ("by-cut", "moving-native")]
    if len(baselines) != 2:
        raise ValueError("expected fixed-column and moving-native baselines")
    for row in [*baselines, windowed]:
        for key in ("source_sha256", "qubits", "moments", "one_wire_gates", "two_wire_gates",
                    "readout_inter_strip_bond_cap", "evolution_inter_strip_bond_cap",
                    "thread_env", "worker_rss_limit_bytes"):
            if selected[key] != row[key]:
                raise ValueError(f"benchmark settings differ for {key}")
        for key in ("reference_archive_sha256", "open_wires_zero_based_q0_first",
                    "other_wires_fixed_to", "configurations_checked", "reference_mass"):
            if selected["published_slice"][key] != row["published_slice"][key]:
                raise ValueError(f"reference slice differs for {key}")
    windows = selected["selection"]["windows"]
    next_moment = 1
    for window in windows:
        if window["first_moment"] != next_moment or window["last_moment"] < next_moment:
            raise ValueError("gap or overlap in selected windows")
        next_moment = window["last_moment"] + 1
    gate_count = selected["one_wire_gates"] + selected["two_wire_gates"]
    if (selected["selection"]["gates"] != gate_count or sum(w["gates"] for w in windows) != gate_count
            or next_moment != selected["moments"] + 1):
        raise ValueError("window coverage disagrees with source")
    if selected["selection"]["switches"] == 0:
        if selected["groups_zero_based_q0_first"] != windowed["groups_zero_based_q0_first"]:
            raise ValueError("zero switches changed group ordering")
        selected_score, fixed_score = (r["published_slice"] for r in (selected, windowed))
        if (abs(selected_score["conditional_expected_linear_xeb"] - fixed_score["conditional_expected_linear_xeb"]) > 1e-11
                or abs(selected_score["approx_mass"] / fixed_score["approx_mass"] - 1) > 1e-10):
            raise ValueError("keeping the layout changed the scored distribution summaries")
    wires = sorted(q for group in selected["groups_zero_based_q0_first"] for q in group)
    if wires != list(range(selected["qubits"])):
        raise ValueError("incomplete final layout")
    # Regrouping may construct a fresh StripMPS. Keep the selector's per-window
    # observations rather than exposing instance-only counters as trajectory totals.
    for key in ("cross_strip_splits", "truncations_above_1e_14", "max_single_split_discarded_weight"):
        selected.pop(key, None)
    return {"baseline_source": prior.name, "runs": [*baselines, windowed, selected],
            "scope": "Distribution conditioned on the published 32 zero bits. All other bits enumerated."}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--merged", action="store_true", help="use merged horizons and the factor spectrum bound")
    p.add_argument("--window-ends", nargs="+", type=int, help=argparse.SUPPRESS)
    p.add_argument("--worker", choices=("fixed", "select"), help=argparse.SUPPRESS)
    p.set_defaults(kernel="reduced", schedule="state-aware-native", evolution_cap=CAP,
                   adaptive_bonds=False, sampling_budget_seconds=0)
    args = p.parse_args()
    if args.worker:
        args.schedule = "by-cut-per-window" if args.worker == "fixed" else "state-aware-native"
        if args.merged:
            args.schedule += "-merged"
        result = run(args, evolve=evolve, score_fn=concentration_scores)
    else:
        cmd = [sys.executable, __file__, str(args.source), str(args.archive), "--worker"]
        mode = ["--merged"] if args.merged else []
        selected = guarded_worker([*cmd, "select", *mode], single_thread_env())
        ends = [str(w["last_moment"]) for w in selected["selection"]["windows"]]
        fixed = guarded_worker([*cmd, "fixed", *mode, "--window-ends", *ends], single_thread_env())
        result = compare(selected, fixed)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
