"""Benchmark sequential conversion at each eligible change of strip orientation."""

import argparse
import json
from pathlib import Path
import sys
import time

from strip_factor_route import run_patch
from strip_full import CAP, guarded_worker, run
from strip_moving_full import concentration_scores
from strip_window_full import single_thread_env


def evolve(groups, moments, cap):
    from layout_factor_sequential import sequential_factors
    from layout_schmidt import factored_vectors, overlap_with_factors
    from strip_moving import evolve_moving, regroup

    def convert(state, target, rank):
        tick = time.perf_counter()
        output = sequential_factors(state, target, rank)
        if output is None:
            new, stats = regroup(state, target, rank)
            return new, dict(method="wire exchanges", **stats)
        new, stats = output
        converted = time.perf_counter()
        if len(state.locations) <= 12:
            import numpy as np
            from strip_width import half_matrices

            old_order = [q for g in state.groups for q in g]
            permutation = [old_order.index(q) for g in target for q in g]
            old = (
                np.matmul(*half_matrices(state.a))
                .reshape((2,) * len(old_order))
                .transpose(permutation)
            )
            overlap = float(
                abs(np.vdot(old.ravel(), np.matmul(*half_matrices(new.a)).ravel())) ** 2
            )
        else:
            overlap = overlap_with_factors(factored_vectors(state, 12), new)[
                "squared_overlap"
            ]
        if abs(overlap - stats["squared_overlap_from_projection"]) > 1e-10:
            raise ArithmeticError("independent overlap check failed")
        return new, dict(
            method="sequential factor projection",
            actual_squared_overlap=overlap,
            conversion_seconds=converted - tick,
            verification_seconds=time.perf_counter() - converted,
            **stats,
        )

    return evolve_moving(
        groups, moments, cap, return_to_columns=False, regroup_fn=convert
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--ideal-24", type=Path)
    p.add_argument(
        "--worker", type=int, choices=(12, 20, 24, 53), help=argparse.SUPPRESS
    )
    p.set_defaults(
        kernel="reduced",
        schedule="sequential-factor-native",
        evolution_cap=CAP,
        adaptive_bonds=False,
        sampling_budget_seconds=0,
    )
    args = p.parse_args()
    if args.worker == 53:

        def apply(_, groups, moments):
            state, stats = evolve(groups, moments, CAP)
            return state, {"moving_orientation": stats}

        result = run(args, evolve=apply, score_fn=concentration_scores)
        # The final layout contains counters only since the last regroup.
        for key in (
            "cross_strip_splits",
            "truncations_above_1e_14",
            "max_single_split_discarded_weight",
        ):
            result.pop(key)
    elif args.worker:
        result = run_patch(
            args.source,
            args.worker,
            args.ideal_24,
            64 if args.worker == 12 else CAP,
            evolve_fn=evolve,
        )
        result["method"] = "sequential-factor-native"
    else:
        cmd = [sys.executable, __file__, str(args.source), str(args.archive)]
        if args.ideal_24:
            cmd += ["--ideal-24", str(args.ideal_24)]
        rows = [
            guarded_worker([*cmd, "--worker", str(width)], single_thread_env())
            for width in (12, 20, 24, 53)
        ]
        result = dict(runs=rows, prior_direct="strip_factor_route.json")
    print(json.dumps(result, indent=2, allow_nan=False))
