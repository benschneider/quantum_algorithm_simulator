"""Search local changes to the cuts of a supplied contraction tree."""
import argparse
import json
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from restore_cuts import TENSOR_LIMIT, WRITE_WEIGHT, score
from slice_cache_plan import ENTRY_BYTES, HERE, select, tree_and_arrays


def exchanges(restored, restored_axes, limit):
    """Rank replacement cuts by work and writes saved per fixed assignment."""
    savings = defaultdict(int)
    for node, _, _ in restored.traverse():
        for axis in restored.get_involved(node):
            savings[axis] += restored.get_flops(node)
        for axis in restored.get_legs(node):
            savings[axis] += WRITE_WEIGHT * restored.get_size(node)

    per_slice = score(restored) // restored.nslices

    def projected_score(axis):
        dimension = restored.size_dict[axis]
        # A participating term shrinks by dimension on each assignment.
        # The other terms must be repeated for that many assignments.
        return dimension * per_slice - (dimension - 1) * savings[axis]

    choices = savings.keys() - set(restored_axes) - set(restored.output)
    return sorted(choices, key=lambda k: (projected_score(k), k))[:limit]


def optimize(tree, *, rounds=3, candidates=12, refine=6, tensor_limit=TENSOR_LIMIT):
    def cost(t):
        reuse = select(t, tensor_limit=tensor_limit)
        return score(t) - (reuse.saving if reuse else 0)

    if ENTRY_BYTES * tree.peak_size() > tensor_limit:
        raise ValueError("Initial tree exceeds tensor limit")
    winner, best = tree, cost(tree)
    history = []
    for _ in range(rounds):
        current = winner
        seen = set()
        feasible = 0
        restored_options = []
        swaps = []

        def compare(t):
            nonlocal winner, best, feasible
            key = frozenset(t.sliced_inds)
            if key in seen:
                return
            seen.add(key)
            if ENTRY_BYTES * t.peak_size() > tensor_limit:
                return
            feasible += 1
            value = cost(t)
            if value < best:
                best, winner = value, t

        removable = [key for key, info in current.sliced_inds.items()
                     if info.inner and info.project is None]
        for n in (1, 2):
            for axes in combinations(removable, n):
                restored = current
                for axis in axes:
                    restored = restored.restore_ind(axis)
                compare(restored)
                if n == 1:
                    restored_options.append(restored)
                for extra in exchanges(restored, axes, candidates):
                    trial = restored.remove_ind(extra)
                    compare(trial)
                    if refine and trial.peak_size() * ENTRY_BYTES <= tensor_limit:
                        swaps.append((score(trial), trial))
                        swaps.sort(key=lambda item: item[0])
                        del swaps[refine:]
        # A restored cut can initially violate memory. A local change in
        # contraction order sometimes makes its lower slice count attainable.
        trials = (restored_options + [t for _, t in swaps]) if refine else []
        for t in trials:
            t = t.subtree_reconfigure(subtree_size=8, maxiter=96, minimize=f"combo-{WRITE_WEIGHT}",
                                      select="random", weight_what="size", seed=311)
            if t.peak_size() * ENTRY_BYTES <= tensor_limit:
                value = cost(t)
                if value < best:
                    best, winner = value, t
        history.append(dict(trials=len(seen), refinements=len(trials), feasible=feasible, cached_score=best,
                            slices=winner.nslices, live_bytes=ENTRY_BYTES*winner.peak_size()))
        if winner is current:
            break
    return winner, history


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, default=HERE / "prefix-warm-step53-tree.json")
    parser.add_argument("--depth", type=int, default=53)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--candidates", type=int, default=12)
    args = parser.parse_args()
    t = tree_and_arrays(args.depth, plan_path=args.plan)[0]
    best, log = optimize(t, rounds=args.rounds, candidates=args.candidates)
    print(json.dumps(dict(history=log, macs=best.contraction_cost(), writes=best.total_write())))
    with args.output.open("x") as f:
        json.dump(dict(path=best.get_ssa_path(), cuts=list(best.sliced_inds)), f)
