"""Choose endpoint orientations using the previous prefix's cut assignments."""

from functools import lru_cache

from extend_prefix_tree import graft
from restore_cuts import score


def candidate_masks(old, new, wires, *, cut_tree=None):
    """Return up to four new orientations before the expensive cut search.

    Price the new shapes with the old cuts (or the supplied incumbent cuts),
    so a bit flip only rebuilds a candidate tree. The final selector must still reselect cuts and check RAM.
    """
    count = len(new.inputs) - len(old.inputs)
    if count <= 0:
        return ()

    source = old if cut_tree is None else cut_tree

    @lru_cache(None)
    def rank(mask):
        tree = graft(old, new, wires, mask)
        for edge, info in source.sliced_inds.items():
            tree.remove_ind_(edge, project=info.project)
        return score(tree), tree.peak_size()

    full = (1 << count) - 1
    even = sum(1 << i for i in range(0, count, 2))
    seeds = tuple(dict.fromkeys((0, full, even, full ^ even)))
    winners = set()
    for start in seeds:
        mask = start
        # Bound setup for wide layers. On a tie preserve the current endpoints.
        for _ in range(3):
            before = mask
            for bit in range(count):
                other = mask ^ (1 << bit)
                if rank(other) < rank(mask):
                    mask = other
            if before == mask:
                break
        if mask not in seeds:
            winners.add(mask)
    return tuple(sorted(winners, key=lambda m: (rank(m), m)))


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path
    from amplitude_slicing import EDITOR
    from extend_prefix_tree import cached_score
    from reselected_amplitude import reselect
    from slice_cache_plan import tree_and_arrays

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("earlier", type=int)
    parser.add_argument("later", type=int)
    parser.add_argument("--earlier-plan", type=Path)
    parser.add_argument("--later-plan", required=True, type=Path)
    parser.add_argument("--use-later-cuts", action="store_true")
    args = parser.parse_args()
    old = tree_and_arrays(args.earlier, plan_path=args.earlier_plan)[0]
    new = tree_and_arrays(args.later, plan_path=args.later_plan)[0]
    wires = json.loads(EDITOR.read_bytes())["num_qubits"]
    for mask in candidate_masks(old, new, wires, cut_tree=new if args.use_later_cuts else None):
        try:
            trial = reselect(graft(old, new, wires, mask))
        except ValueError:
            print(json.dumps(dict(mask=mask, fits=False)))
        else:
            print(json.dumps(dict(mask=mask, fits=True, slices=trial.nslices,
                                  macs=trial.contraction_cost(), cached_score=cached_score(trial))))
