"""Use a factor projection for eligible conversions on the moving-cut trajectory."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

from strip_full import CAP, LIMIT, guarded_worker, peak_rss, run
from strip_moving_full import concentration_scores
from strip_window_full import single_thread_env


def convert(state, target, cap):
    from layout_factor_project import project_factors
    from strip_moving import regroup

    result = project_factors(state, target, cap)
    if result is None:
        state, info = regroup(state, target, cap)
        return state, {"method": "wire exchanges", **info}
    state, info = result
    return state, {"method": "factor projection", **info}


def evolve(groups, moments, cap):
    from strip_moving import evolve_moving

    state, details = evolve_moving(groups, moments, cap, return_to_columns=False, regroup_fn=convert)
    if sum(len(moment) for moment in moments) != details["gates"]:
        raise ValueError("incomplete source trajectory")
    if {wire for group in state.groups for wire in group} != {wire for group in groups for wire in group}:
        raise ValueError("missing wires in native layout")
    return state, details


def evolve_full(args, groups, moments):
    state, details = evolve(groups, moments, CAP)
    return state, {"moving_orientation": details}


def run_patch(source, width, ideal_path, cap, *, evolve_fn=evolve):
    import cirq
    import numpy as np

    from depth_reference import DIGEST
    from strip_width import geometry, score
    from strip_window_exact import IDEAL_24_SHA256, check_norm

    wires, groups, order, _, moments = geometry(source, width // 4, "columns")
    start = time.perf_counter()
    state, diagnostics = evolve_fn(groups, moments, cap)
    seconds = time.perf_counter() - start
    evolution_rss = peak_rss()
    final_order = [q for g in state.groups for q in g]
    digest = None
    if width == 24 and ideal_path:
        with ideal_path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != IDEAL_24_SHA256:
            raise ValueError("24-wire ideal reference differs")
        reference = np.load(ideal_path, mmap_mode="r").reshape((2,)*width)
        reference = reference.transpose([order.index(w) for w in final_order]).ravel()
    else:
        reference = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            moments, qubit_order=final_order).final_state_vector
    check_norm(reference)
    scores = score(reference, state.a)
    if width == 12 and scores["max_abs_amplitude_error"] > 2e-12:
        raise ArithmeticError("untruncated 12-wire control failed")
    peak = peak_rss()
    if peak > LIMIT:
        raise MemoryError("worker reached 4 GiB")
    return dict(method="factor-moving-native", qubits=width, cap=cap, gates=diagnostics["gates"],
                source_sha256=DIGEST, moments=len(moments), diagnostics=diagnostics,
                origin_wire_order=[wires.index(q) for q in final_order], evolution_seconds=seconds,
                evolution_peak_bytes=evolution_rss, peak_through_scoring_bytes=peak,
                reference_sha256=digest, outputs_scored=reference.size, score=scores)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--ideal-24", type=Path)
    p.add_argument("--worker", type=int, choices=(12, 20, 24, 53), help=argparse.SUPPRESS)
    p.set_defaults(kernel="reduced", schedule="factor-moving-native", evolution_cap=CAP, adaptive_bonds=False,
                   sampling_budget_seconds=0)
    args = p.parse_args()
    if args.worker == 53:
        result = run(args, evolve=evolve_full, score_fn=concentration_scores)
        for key in ("cross_strip_splits", "truncations_above_1e_14", "max_single_split_discarded_weight"):
            result.pop(key)
    elif args.worker:
        cap = 64 if args.worker == 12 else CAP
        result = run_patch(args.source, args.worker, args.ideal_24, cap)
    else:
        cmd = [sys.executable, __file__, str(args.source), str(args.archive)]
        if args.ideal_24:
            cmd += ["--ideal-24", str(args.ideal_24)]
        rows = [guarded_worker([*cmd, "--worker", str(width)], single_thread_env()) for width in (12, 20, 24, 53)]
        old_patches = json.loads(Path(__file__).with_name("strip_moving_patch_native.json").read_text())["runs"]
        old_full = json.loads(Path(__file__).with_name("strip_moving_full.json").read_text())["runs"]
        old_patches = [r for r in old_patches if r["cap"] == CAP and r["qubits"] in (20, 24)]
        old_full, = [r for r in old_full if r["schedule"] == "moving-native"]
        for old, new in zip(sorted(old_patches, key=lambda r: r["qubits"]), rows[1:3], strict=True):
            for key in ("qubits", "cap", "source_sha256", "moments", "gates", "origin_wire_order", "outputs_scored"):
                if old[key] != new[key]:
                    raise ValueError(f"incompatible patch baseline: {key}")
        if rows[-1]["groups_zero_based_q0_first"] != old_full["groups_zero_based_q0_first"]:
            raise ValueError("full native grouping differs")
        for key in ("reference_archive_sha256", "configurations_checked", "reference_mass"):
            if rows[-1]["published_slice"][key] != old_full["published_slice"][key]:
                raise ValueError("full slice differs")
        result = dict(runs=rows, prior_patch_baseline="strip_moving_patch_native.json",
                      prior_full_baseline="strip_moving_full.json", full_baseline_schedule="moving-native")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
