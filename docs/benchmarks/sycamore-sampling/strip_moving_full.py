"""Score moving orientations on the published 53-wire 20-cycle reference slice."""
import argparse
import json
from pathlib import Path
import sys

from strip_full import CAP, guarded_worker, run, slice_scores
from strip_window_full import single_thread_env


def evolve(args, groups, moments):
    from strip_moving import evolve_moving
    model, diagnostics = evolve_moving(groups, moments, CAP, return_to_columns=args.worker == "columns")
    return model, {"moving_orientation": diagnostics}


def concentration_scores(chain, archive):
    import numpy as np
    from published_slice import subspace

    score = slice_scores(chain, archive)
    q = np.abs(subspace(chain))**2
    q /= q.sum()
    collision = float(q @ q)
    n = len(q)
    # Under random permutation of the ideal labels with p and q otherwise fixed,
    # the centered dot product has an exact finite-population variance.
    variance = score["reference_conditional_self_linear_xeb"] * (n * collision - 1) / (n - 1)
    sigma = float(np.sqrt(variance))
    score.update(effective_support=1 / collision, max_conditional_probability=float(q.max()),
                 random_label_xeb_sd=sigma, random_label_xeb_sd_units=score["conditional_expected_linear_xeb"]/sigma)
    return score


def compare(fixed, moving):
    for key in ("source_sha256", "qubits", "moments", "one_wire_gates", "two_wire_gates",
                "readout_inter_strip_bond_cap",
                "evolution_inter_strip_bond_cap", "thread_env", "worker_rss_limit_bytes"):
        if moving[key] != fixed[key]:
            raise ValueError(f"baseline settings differ for {key}")
    for key in ("reference_archive_sha256", "open_wires_zero_based_q0_first",
                "other_wires_fixed_to", "configurations_checked", "reference_mass"):
        if moving["published_slice"][key] != fixed["published_slice"][key]:
            raise ValueError(f"baseline reference differs for {key}")
    diagnostic = moving["moving_orientation"]
    if diagnostic["gates"] != moving["one_wire_gates"] + moving["two_wire_gates"]:
        raise ValueError("gate coverage mismatch")
    changes = diagnostic["conversions"]
    diagnostic["exchange_count"] = sum(row["exchanges"] for row in changes)
    diagnostic["conversion_seconds"] = sum(row["seconds"] for row in changes)
    diagnostic["lossy_exchanges"] = sum(row["losses_on_exchange"] for row in changes)
    diagnostic["lossy_repacking_splits"] = sum(row["losses_on_repacking"] for row in changes)
    # The generic strip reporter inspects only the final StripMPS instance.
    # Each regroup creates a new instance. Retain only the trajectory counters.
    for key in ("cross_strip_splits", "truncations_above_1e_14", "max_single_split_discarded_weight"):
        moving.pop(key, None)
    return {"baseline_source": "strip_path_full.json, fixed columns, by-cut",
            "runs": [fixed, moving],
            "score_scope": "All 2^21 outputs of one published slice with 32 fixed zero bits."}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--worker", choices=("columns", "native"), help=argparse.SUPPRESS)
    p.set_defaults(kernel="reduced", schedule="moving", evolution_cap=CAP, adaptive_bonds=False,
                   sampling_budget_seconds=0)
    args = p.parse_args()
    if args.worker:
        args.schedule = f"moving-{args.worker}"
        result = run(args, evolve=evolve, score_fn=concentration_scores)
    else:
        prior = json.loads(Path(__file__).with_name("strip_path_full.json").read_text())
        fixed, = (row for row in prior["runs"] if row["schedule"] == "by-cut")
        result = None
        for layout in ("columns", "native"):
            cmd = [sys.executable, __file__, str(args.source), str(args.archive), "--worker", layout]
            moving = guarded_worker(cmd, single_thread_env())
            pair = compare(fixed, moving)
            if result is None:
                result = pair
            else:
                result["runs"].append(moving)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
