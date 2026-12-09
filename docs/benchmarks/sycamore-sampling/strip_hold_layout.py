"""Compare keeping the current layout with a round trip during one interior window."""

import argparse
import json
import sys
from pathlib import Path
from time import perf_counter

import cirq
import numpy as np

from strip_factor_refined_route import convert
from strip_factor_route import run_patch
from strip_full import CAP, guarded_worker, run
from strip_moving import choose_groups, evolve_moving
from strip_moving_full import concentration_scores
from strip_width import geometry, half_matrices, score
from strip_window import with_cap
from strip_window_full import single_thread_env


def layouts(groups):
    columns = tuple(map(tuple, groups))
    rows = {}
    for group in columns:
        for q in group:
            rows.setdefault(q.row, []).append(q)
    return columns, tuple(tuple(row) for _, row in sorted(rows.items()))


def excursion(groups, moments):
    """Select the first full out-and-back after the initial conversion."""
    choices = layouts(groups)
    current = choices[0]
    switches = []
    for start in range(0, len(moments), 8):
        target = choose_groups(choices, current, moments[start : start + 8])
        if target != current:
            switches.append(start)
            current = target
    if len(switches) < 3:
        raise ValueError("circuit has no complete excursion after its first switch")
    return switches[1:3]


def evolve(groups, moments, cap, transient_cap):
    from strip_mps import StripMPS

    start, end = excursion(groups, moments)
    choices = layouts(groups)
    current = choices[0]
    state = StripMPS(current, cap)
    changes = []
    gates = crossings = 0
    for index in range(0, len(moments), 8):
        window = moments[index : index + 8]
        holding = start <= index < end
        target = current if holding else choose_groups(choices, current, window)
        if index == end and state.cap != cap:
            state.round_bonds(cap)
            state = with_cap(state, cap)
        if target != current:
            state, info = convert(state, target, cap)
            changes.append(dict(after_moments=index, **info))
            current = target
        if index == start and transient_cap != cap:
            state = with_cap(state, transient_cap)
        for moment in window:
            gates += len(moment)
            crossings += sum(
                len({state.locations[q][0] for q in op.qubits}) > 1 for op in moment
            )
        state.evolve(window, schedule="by-cut")
    if gates != sum(map(len, moments)) or max(t.shape[-1] for t in state.a) > cap:
        raise ValueError("incomplete circuit or invalid final rank")
    return state, dict(
        gates=gates,
        crossing_gates=crossings,
        tested_interval=[start, end],
        transient_cap=transient_cap,
        conversions=changes,
    )


def local_control(source, width, cap):
    _, groups, _, _, moments = geometry(source, width // 4, "columns")
    start, end = excursion(groups, moments)
    # One shared incoming state. Evolve that candidate exactly through the interval.
    incoming, _ = evolve_moving(
        groups, moments[:start], cap, return_to_columns=False, regroup_fn=convert
    )
    left, right = half_matrices(incoming.a)
    order = [q for group in incoming.groups for q in group]
    reference = (
        cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
        .simulate(
            moments[start:end], qubit_order=order, initial_state=(left @ right).ravel()
        )
        .final_state_vector
    )
    rows = []
    tick = perf_counter()
    columns = layouts(groups)[0]
    moved, _ = convert(incoming, columns, cap)
    moved.evolve(moments[start:end], schedule="by-cut")
    returned, _ = convert(moved, incoming.groups, cap)
    rows.append(
        dict(
            method="round trip",
            seconds=perf_counter() - tick,
            score=score(reference, returned.a),
        )
    )
    for transient_cap in sorted({cap, 64, 128}):
        trial = with_cap(incoming, transient_cap)
        tick = perf_counter()
        trial.evolve(moments[start:end], schedule="by-cut")
        evolve_seconds = perf_counter() - tick
        before = score(reference, trial.a)
        tick = perf_counter()
        trial.round_bonds(cap)
        rows.append(
            dict(
                method="hold layout",
                transient_cap=transient_cap,
                evolve_seconds=evolve_seconds,
                round_seconds=perf_counter() - tick,
                before_round=before,
                score=score(reference, trial.a),
            )
        )
    if width == 12 and any(r["score"]["max_abs_amplitude_error"] > 2e-12 for r in rows):
        raise ArithmeticError("exact excursion control failed")
    return dict(interval=[start, end], qubits=width, cap=cap, runs=rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--ideal-24", type=Path, required=True)
    p.add_argument("--worker", type=int, choices=(12, 20, 24, 53))
    p.add_argument("--local", action="store_true")
    p.add_argument("--transient-cap", type=int, choices=(32, 64), default=32)
    p.set_defaults(
        kernel="reduced",
        schedule="hold-layout",
        evolution_cap=CAP,
        adaptive_bonds=False,
        sampling_budget_seconds=0,
    )
    args = p.parse_args()
    cap = 64 if args.worker == 12 else CAP

    def evolve_trial(groups, moments, cap):
        return evolve(groups, moments, cap, max(cap, args.transient_cap))

    if args.worker and args.local:
        result = local_control(args.source, args.worker, cap)
    elif args.worker == 53:

        def apply(_, groups, moments):
            state, info = evolve_trial(groups, moments, CAP)
            return state, dict(moving_orientation=info)

        result = run(args, evolve=apply, score_fn=concentration_scores)
        for key in (
            "cross_strip_splits",
            "truncations_above_1e_14",
            "max_single_split_discarded_weight",
        ):
            result.pop(key)
    elif args.worker:
        result = run_patch(
            args.source, args.worker, args.ideal_24, cap, evolve_fn=evolve_trial
        )
        result["method"] = "hold-layout"
    else:
        command = [
            sys.executable,
            __file__,
            str(args.source),
            str(args.archive),
            "--ideal-24",
            str(args.ideal_24),
            "--worker",
        ]

        def measure(n, *flags):
            return guarded_worker([*command, str(n), *flags], single_thread_env())

        result = dict(
            shared_input_controls=[measure(n, "--local") for n in (12, 20, 24)],
            full_trajectories=[measure(n) for n in (12, 20, 24, 53)],
            full_wider_trajectories=[
                measure(n, "--transient-cap", "64") for n in (20, 24, 53)
            ],
            baseline="strip_factor_refined_route.json",
        )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
