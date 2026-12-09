"""Rebuild the state at a layout change by applying the source prefix in its target layout."""

import argparse
import json
from pathlib import Path
import sys
import time

from strip_factor_route import run_patch
from strip_full import CAP, LIMIT, guarded_worker, peak_rss, run
from strip_window_full import single_thread_env


def layout_plan(groups, moments):
    from strip_hold_layout import layouts
    from strip_moving import choose_groups

    candidates = layouts(groups)
    current = candidates[0]
    plan = []
    switches = []
    for start in range(0, len(moments), 8):
        target = choose_groups(candidates, current, moments[start : start + 8])
        plan.append(target)
        if target != current:
            switches.append(start)
        current = target
    if len(switches) < 2:
        raise ValueError("need two layout changes for this comparison")
    return plan, switches[1]


def trajectory(groups, moments, cap, method, *, checkpoint_only=False):
    from strip_factor_refined_route import convert
    from strip_mps import StripMPS

    plan, checkpoint = layout_plan(groups, moments)
    checkpoint_layout = plan[checkpoint // 8]
    # In a one-shot run the discarded first trajectory can be elided entirely.
    # At every window the real state receives only new source moments.
    actual = [
        checkpoint_layout if method == "replay" and 8 * i < checkpoint else target
        for i, target in enumerate(plan)
    ]
    state = StripMPS(actual[0], cap)
    previous = actual[0]
    gates = crossings = executed_moments = truncations = 0
    switches = []
    prefix_gates = sum(map(len, moments[:checkpoint]))
    for i, layout in enumerate(actual):
        start = 8 * i
        if layout != previous:
            state, stats = convert(state, layout, cap)
            switches.append(dict(after_moments=start, method=stats["method"]))
            previous = layout
        if start == checkpoint:
            if gates != prefix_gates or tuple(state.groups) != checkpoint_layout:
                raise AssertionError("incorrect state or layout at checkpoint")
            if checkpoint_only:
                break
        if start != executed_moments:
            raise ValueError("source moments must execute once in order")
        window = moments[start : start + 8]
        executed_moments += len(window)
        gates += sum(map(len, window))
        crossings += sum(
            len({state.locations[q][0] for q in op.qubits}) > 1
            for m in window
            for op in m
        )
        before = state.truncations
        state.evolve(window, schedule="by-cut")
        truncations += state.truncations - before
    expected = moments[:checkpoint] if checkpoint_only else moments
    if executed_moments != len(expected) or gates != sum(map(len, expected)):
        raise ValueError("incomplete trajectory")
    return state, dict(
        gates=gates,
        executed_moments=executed_moments,
        checkpoint=checkpoint,
        prefix_gates=prefix_gates,
        crossing_gates=crossings,
        gate_truncations=truncations,
        conversions=switches,
    )


def patch_prefix(args, width):
    import cirq
    import numpy as np
    from depth_reference import DIGEST
    from strip_width import geometry, score
    from strip_window_exact import check_norm

    _, groups, _, _, moments = geometry(args.source, width // 4, "columns")
    plan, checkpoint = layout_plan(groups, moments)
    order = [q for g in plan[checkpoint // 8] for q in g]
    tick = time.perf_counter()
    # One independent dense ideal vector for both prefix candidates.
    reference = (
        cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
        .simulate(moments[:checkpoint], qubit_order=order)
        .final_state_vector
    )
    check_norm(reference)
    reference_seconds = time.perf_counter() - tick
    rows = []
    for method in ("baseline", "replay"):
        tick = time.perf_counter()
        state, details = trajectory(
            groups, moments, 64 if width == 12 else CAP, method, checkpoint_only=True
        )
        secs = time.perf_counter() - tick
        if order != [q for g in state.groups for q in g]:
            raise ValueError("reference order mismatch")
        scores = score(reference, state.a)
        if width == 12 and scores["max_abs_amplitude_error"] > 2e-12:
            raise ValueError("untruncated prefix failed")
        rows.append(
            dict(method=method, prefix_evolution_seconds=secs, score=scores, **details)
        )
    return dict(
        qubits=width,
        source_sha256=DIGEST,
        dense_reference_seconds=reference_seconds,
        scored_outputs=len(reference),
        methods=rows,
        peak_bytes=peak_rss(),
    )


def full_prefix(args):
    from csv import DictReader
    import numpy as np
    from depth_reference import DIGEST, load_circuit
    from hardware_label_readout import amplitudes

    wires, moments = load_circuit(args.source)
    groups = [
        sorted((q for q in wires if q.col == col), key=lambda q: q.row)
        for col in sorted({q.col for q in wires})
    ]
    _, step = layout_plan(groups, moments)
    reference_path = Path(__file__).with_name("amplitude_reference.csv")
    with reference_path.open() as stream:
        (row,) = [r for r in DictReader(stream) if int(r["step"]) == step]
    ref = complex(float(row["cirq_quimb_real"]), float(row["cirq_quimb_imag"]))
    methods = []
    for m in ("baseline", "replay"):
        tick = time.perf_counter()
        state, stats = trajectory(groups, moments, CAP, m, checkpoint_only=True)
        seconds = time.perf_counter() - tick
        (amp,) = amplitudes(
            state, wires, np.array([0], dtype=np.uint64), left_is_q0=True
        )
        methods.append(
            dict(
                method=m,
                prefix_evolution_seconds=seconds,
                all_zero_amplitude=[amp.real, amp.imag],
                absolute_error=float(abs(amp - ref)),
                **stats,
            )
        )
    return dict(
        qubits=len(wires),
        source_sha256=DIGEST,
        scored_outputs=1,
        address="0" * len(wires),
        reference=reference_path.name,
        ideal_amplitude=[ref.real, ref.imag],
        methods=methods,
        peak_bytes=peak_rss(),
    )


def full(args, width, method):
    def evolve(groups, moments, cap):
        return trajectory(groups, moments, cap, method)

    if width == 53:
        from strip_moving_full import concentration_scores

        def whole(_, groups, moments):
            state, diagnostics = evolve(groups, moments, CAP)
            return state, dict(diagnostics=diagnostics)

        result = run(args, evolve=whole, score_fn=concentration_scores)
        for k in (
            "cross_strip_splits",
            "truncations_above_1e_14",
            "max_single_split_discarded_weight",
        ):
            result.pop(k)
    else:
        result = run_patch(
            args.source,
            width,
            args.ideal_24,
            64 if width == 12 else CAP,
            evolve_fn=evolve,
        )
    result["method"] = method
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--ideal-24", type=Path, required=True)
    p.add_argument(
        "--widths",
        nargs="+",
        type=int,
        choices=(12, 20, 24, 53),
        default=(12, 20, 24, 53),
    )
    p.add_argument("--worker", choices=("baseline", "replay", "prefix"))
    p.set_defaults(
        kernel="reduced",
        schedule="target-prefix",
        evolution_cap=CAP,
        adaptive_bonds=False,
        sampling_budget_seconds=0,
    )
    args = p.parse_args()
    if args.worker:
        (width,) = args.widths
        result = (
            (full_prefix(args) if width == 53 else patch_prefix(args, width))
            if args.worker == "prefix"
            else full(args, width, args.worker)
        )
        if peak_rss() > LIMIT:
            raise MemoryError("worker exceeded 4 GiB")
    else:
        cmd = [
            sys.executable,
            __file__,
            str(args.source),
            str(args.archive),
            "--ideal-24",
            str(args.ideal_24),
        ]
        runs, prefixes = [], []
        for n in args.widths:
            for m in ("baseline", "replay", "prefix"):
                row = guarded_worker(
                    [*cmd, "--widths", str(n), "--worker", m], single_thread_env()
                )
                (prefixes if m == "prefix" else runs).append(row)
        for a, b in zip(runs[::2], runs[1::2], strict=True):
            keys = ["source_sha256", "qubits", "moments"]
            if a["qubits"] == 53:
                keys += [
                    "one_wire_gates",
                    "two_wire_gates",
                    "groups_zero_based_q0_first",
                ]
                if (
                    a["published_slice"]["reference_archive_sha256"]
                    != b["published_slice"]["reference_archive_sha256"]
                ):
                    raise ValueError("full slice reference differs")
            else:
                keys += [
                    "gates",
                    "reference_sha256",
                    "origin_wire_order",
                    "outputs_scored",
                ]
            if any(a[k] != b[k] for k in keys):
                raise ValueError("trajectory mismatch")
            if a["diagnostics"]["prefix_gates"] != b["diagnostics"]["prefix_gates"]:
                raise ValueError("prefix count mismatch")
        result = dict(rss_limit_bytes=LIMIT, runs=runs, ideal_prefix_checks=prefixes)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
