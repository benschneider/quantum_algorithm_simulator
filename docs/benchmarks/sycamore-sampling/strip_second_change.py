"""Compare two trajectories that differ only at the second layout change."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

from strip_factor_route import run_patch
from strip_full import CAP, LIMIT, guarded_worker, peak_rss, run
from strip_window_full import single_thread_env


class WorkspaceLimit(Exception):
    pass


class CheckpointScored(Exception):
    """Exit the independent overlap worker as soon as it has scored the switch."""


def bridge_overlap(source, output, shots, seed=91831):
    """Estimate <source|output> using separate Born draws from each state."""
    import numpy as np
    from hardware_label_readout import amplitudes
    from strip_full import draw_sites, site_readout

    if shots < 2:
        raise ValueError("need at least two shots per stratum for the variance")
    wires = list(source.locations)
    if set(output.locations) != set(wires) or len(wires) > 63:
        raise ValueError("the states must share at most 63 logical wires")
    for state in (source, output):
        state.move_center(0)
    powers = 1 << np.arange(len(wires) - 1, -1, -1, dtype=np.uint64)
    strata = []
    averages, covariances, classical, classical_variances = [], [], [], []
    for i, state in enumerate((source, output)):
        # Separate reproducible streams for the fixed-size independent strata.
        rng = np.random.default_rng(np.random.SeedSequence([seed, i]))
        readouts = [site_readout(a) for a in state.a]
        groups = [[wires.index(q) for q in g] for g in state.groups]
        contributions = []
        for offset in range(0, shots, 512):
            count = min(512, shots - offset)
            data = draw_sites(readouts, groups, rng, count)
            x = (data[:, :-1] - ord("0")).astype(np.uint64) @ powers
            a, b = [
                amplitudes(st, wires, x, left_is_q0=True) for st in (source, output)
            ]
            f = 2 * a.conj() * b / (abs(a) ** 2 + abs(b) ** 2)
            if not np.isfinite(f).all() or np.max(abs(f)) > 1 + 1e-12:
                raise ArithmeticError("invalid bridge overlap contribution")
            contributions.append(np.column_stack((f.real, f.imag)))
        values = np.concatenate(contributions)
        length = np.linalg.norm(values, axis=1)
        # E_mix |f| = sum sqrt(p q); E_mix |f|² = sum 2 p q / (p + q).
        diagnostics = np.column_stack((length, length**2))
        classical.append(diagnostics.mean(axis=0))
        classical_variances.append(diagnostics.var(axis=0, ddof=1) / shots)
        avg = values.mean(axis=0)
        cov = np.cov(values.T) / shots
        strata.append(
            dict(
                sample_from=("incoming", "converted")[i],
                mean_re_im=avg.tolist(),
                standard_error_re_im=np.sqrt(cov.diagonal()).tolist(),
            )
        )
        averages.append(avg)
        covariances.append(cov)
    avg = 0.5 * (averages[0] + averages[1])
    cov = 0.25 * (covariances[0] + covariances[1])
    bias = np.trace(cov)
    bc, harmonic = np.mean(classical, axis=0)
    bc_se, harmonic_se = np.sqrt(0.25 * np.sum(classical_variances, axis=0))
    # Bonferroni-normal 95% rectangle for the complex mean, projected to |.|².
    half = 2.241403 * np.sqrt(cov.diagonal())
    lower = np.maximum(abs(avg) - half, 0.0)
    upper = abs(avg) + half
    return dict(
        seed=seed,
        shots_per_state=shots,
        strata=strata,
        overlap_re_im=avg.tolist(),
        standard_error_re_im=np.sqrt(cov.diagonal()).tolist(),
        covariance_of_mean=cov.tolist(),
        bhattacharyya_coefficient=float(bc),
        bhattacharyya_standard_error=float(bc_se),
        harmonic_probability_overlap=float(harmonic),
        harmonic_standard_error=float(harmonic_se),
        squared_overlap_plugin=float(avg @ avg),
        estimated_plugin_bias=float(bias),
        squared_overlap_bias_corrected=float(avg @ avg - bias),
        squared_overlap_approx_95_interval=[float(lower @ lower), float(upper @ upper)],
    )


def evolve(groups, moments, cap, method, bridge_shots=0):
    import numpy as np

    from strip_factor_refined_route import convert as baseline
    from strip_moving import evolve_moving
    from strip_moving_direct import flatten, reorder
    from strip_width import half_matrices, score

    switches = 0

    def convert(state, target, rank):
        nonlocal switches
        switches += 1
        if switches != 2:
            return baseline(state, target, rank)
        # The two workers must start with byte-identical input for the comparison.
        key = hashlib.sha256()
        for a in state.a:
            key.update(str(a.shape).encode())
            key.update(np.ascontiguousarray(a).view(np.uint8))
        width = len(state.locations)
        incoming = None
        if width <= 24:
            left, right = half_matrices(state.a)
            incoming = reorder(
                (left @ right).ravel(), flatten(state.groups), flatten(target)
            )
        tick = time.perf_counter()
        if method == "row-zip":
            from layout_row_zip import convert as row_zip

            outcome = row_zip(state, target, rank)
            if outcome is None:
                raise WorkspaceLimit(
                    "row-zip declined this conversion under its workspace allowance"
                )
            result, info = outcome
            info = {**info, "method": method}
        else:
            result, info = baseline(state, target, rank)
        seconds = time.perf_counter() - tick
        if bridge_shots:
            bridge_start = time.perf_counter()
            bridge = bridge_overlap(state, result, bridge_shots)
            if incoming is not None:
                left, right = half_matrices(result.a)
                actual = (left @ right).ravel()
                exact = np.vdot(incoming, actual)
                components = np.array([exact.real, exact.imag])
                errors = np.abs(components - bridge["overlap_re_im"])
                if np.any(
                    errors > 5 * np.array(bridge["standard_error_re_im"]) + 1e-10
                ):
                    raise ArithmeticError(
                        "bridge differs from dense overlap by more than five standard errors"
                    )
                bridge["exact_overlap_re_im"] = components.tolist()
                bridge["exact_squared_overlap"] = float(abs(exact) ** 2)
                exact_bc = np.abs(incoming) @ np.abs(actual)
                bridge["exact_bhattacharyya"] = float(exact_bc)
                if (
                    abs(exact_bc - bridge["bhattacharyya_coefficient"])
                    > 5 * bridge["bhattacharyya_standard_error"] + 1e-10
                ):
                    raise ArithmeticError("bridge differs from exact magnitude overlap")
            raise CheckpointScored(
                dict(
                    qubits=width,
                    method=method,
                    incoming_tensor_sha256=key.hexdigest(),
                    bridge_seconds=time.perf_counter() - bridge_start,
                    peak_bytes=peak_rss(),
                    **bridge,
                )
            )
        retained = (
            None if incoming is None else score(incoming, result.a)["squared_overlap"]
        )
        return result, {
            **info,
            "incoming_tensor_sha256": key.hexdigest(),
            "conversion_seconds": seconds,
            "incoming_squared_overlap": retained,
            "validation_outputs": 0 if incoming is None else len(incoming),
        }

    state, info = evolve_moving(
        groups, moments, cap, return_to_columns=False, regroup_fn=convert
    )
    if switches < 2 or info["gates"] != sum(map(len, moments)):
        raise ValueError("incomplete trajectory")
    return state, info


def worker(args):
    from strip_moving_full import concentration_scores

    def apply(groups, moments, cap):
        return evolve(groups, moments, cap, args.method, args.bridge_shots)

    if args.width == 53:

        def full(_, groups, moments):
            state, details = apply(groups, moments, CAP)
            return state, {"moving_orientation": details}

        result = run(args, evolve=full, score_fn=concentration_scores)
        details = result["moving_orientation"]
        for field in (
            "cross_strip_splits",
            "truncations_above_1e_14",
            "max_single_split_discarded_weight",
        ):
            result.pop(field)
    else:
        result = run_patch(
            args.source,
            args.width,
            args.ideal_24,
            64 if args.width == 12 else CAP,
            evolve_fn=apply,
        )
        details = result["diagnostics"]
    if peak_rss() > LIMIT:
        raise WorkspaceLimit("worker peak RSS exceeded 4 GiB")
    result["second_change"] = details["conversions"][1].copy()
    result["method"] = args.method
    return result


def compare(rows):
    for width in {r["qubits"] for r in rows}:
        pair = [r for r in rows if r["qubits"] == width and "second_change" in r]
        if len(pair) != 2:
            continue
        a, b = pair
        for k in (
            "after_moments",
            "incoming_tensor_sha256",
            "to",
            "validation_outputs",
        ):
            if a["second_change"][k] != b["second_change"][k]:
                raise ValueError(f"input mismatch at {width} wires in {k}")
        if width == 53:
            keys = (
                "groups_zero_based_q0_first",
                "one_wire_gates",
                "two_wire_gates",
                "source_sha256",
                "moments",
            )
            for k in (
                "configurations_checked",
                "reference_archive_sha256",
                "reference_mass",
            ):
                if a["published_slice"][k] != b["published_slice"][k]:
                    raise ValueError(f"slice mismatch in {k}")
        else:
            keys = (
                "cap",
                "gates",
                "reference_sha256",
                "origin_wire_order",
                "source_sha256",
                "moments",
                "outputs_scored",
            )
        for k in keys:
            if a[k] != b[k]:
                raise ValueError(f"circuit mismatch in {k}")


def attach_bridge(result, bridges):
    for b in bridges:
        if "incoming_tensor_sha256" not in b:
            continue
        (row,) = [
            r
            for r in result["runs"]
            if r["method"] == b["method"] and r["qubits"] == b["qubits"]
        ]
        if (
            row["second_change"]["incoming_tensor_sha256"]
            != b["incoming_tensor_sha256"]
        ):
            raise ValueError(
                "second-switch state differs in the independent overlap worker"
            )
    result["bridge_overlap"] = bridges


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--ideal-24", type=Path, required=True)
    parser.add_argument(
        "--methods",
        choices=("baseline", "row-zip"),
        nargs="+",
        default=("baseline", "row-zip"),
    )
    parser.add_argument(
        "--widths",
        choices=(12, 20, 24, 53),
        type=int,
        nargs="+",
        default=(12, 20, 24, 53),
    )
    parser.add_argument("--worker", action="store_true")
    parser.add_argument(
        "--bridge-shots",
        type=int,
        default=0,
        help="also run separate overlap workers at 12, 20, and 53 wires, drawing this many shots from each state",
    )
    parser.set_defaults(
        kernel="reduced",
        schedule="second-change-native",
        evolution_cap=CAP,
        adaptive_bonds=False,
        sampling_budget_seconds=0,
    )
    args = parser.parse_args()
    if args.worker:
        (args.method,) = args.methods
        (args.width,) = args.widths
        try:
            result = worker(args)
        except CheckpointScored as outcome:
            (result,) = outcome.args
        except WorkspaceLimit as exc:
            result = dict(
                qubits=args.width,
                method=args.method,
                status="declined",
                reason=str(exc),
                peak_bytes=peak_rss(),
            )
    else:
        cmd = [
            sys.executable,
            __file__,
            str(args.source),
            str(args.archive),
            "--ideal-24",
            str(args.ideal_24),
            "--worker",
        ]

        def runs(widths, shots):
            rows = []
            for n in widths:
                for m in args.methods:
                    command = [
                        *cmd,
                        "--widths",
                        str(n),
                        "--methods",
                        m,
                        "--bridge-shots",
                        str(shots),
                    ]
                    try:
                        rows.append(guarded_worker(command, single_thread_env()))
                    except MemoryError as exc:
                        rows.append(
                            dict(qubits=n, method=m, status="declined", reason=str(exc))
                        )
            return rows

        rows = runs(args.widths, 0)
        compare(rows)
        result = dict(rss_limit_bytes=LIMIT, runs=rows)
        if args.bridge_shots:
            bridges = runs([n for n in args.widths if n != 24], args.bridge_shots)
            attach_bridge(result, bridges)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
