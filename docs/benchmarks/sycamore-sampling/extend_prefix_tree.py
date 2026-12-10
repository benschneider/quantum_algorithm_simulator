"""Extend a scalar contraction order through a disjoint layer of two-wire gates."""
import argparse
import json
from pathlib import Path
import cotengra as ct

from amplitude_slicing import EDITOR
from reselected_amplitude import reselect
from restore_cuts import TENSOR_LIMIT, score
from slice_cache_plan import select, tree_and_arrays


def graft(old, new, wires, orientations=0):
    """Reuse the old tree interior, reattaching each changed output pair at one end."""
    if not 0 < wires <= min(len(old.inputs), len(new.inputs)):
        raise ValueError("Invalid output wire count")
    shared = len(old.inputs) - wires
    finish = len(new.inputs) - wires
    if old.inputs[:shared] != new.inputs[:shared] or finish < shared:
        raise ValueError("Prefix gate indices differ")

    def boundary(inputs):
        if any(len(row) != 1 for row in inputs):
            raise ValueError("Expected fixed single-wire outputs")
        ends = {row[0]: i for i, row in enumerate(inputs)}
        if len(ends) != wires:
            raise ValueError("Repeated output wire")
        return ends

    previous = boundary(old.inputs[shared:])
    current = boundary(new.inputs[finish:])
    ssa = []

    def join(a, b):
        if a is None:
            return b
        if b is None:
            return a
        ssa.append((a, b))
        return len(new.inputs) + len(ssa) - 1

    # New final rows can be contracted into their own gate before either
    # endpoint meets the prefix. The result still acts on both old wire ends.
    leaves = list(range(shared)) + [None] * wires
    used = set()
    emitted = set()
    for offset, row in enumerate(new.inputs[shared:finish]):
        if len(row) != 4:
            raise ValueError("Expected one appended two-wire layer")
        a, b, c, d = row
        if (a == b or c == d or {a, b} - current.keys() or {a, b} & emitted
                or {c, d} - previous.keys() or {c, d} & used):
            raise ValueError("New gates must connect disjoint pairs of old wire ends")
        used.update((c, d))
        emitted.update((a, b))
        node = join(join(shared + offset, finish + current[a]), finish + current[b])
        anchor = d if orientations >> offset & 1 else c
        leaves[shared + previous[anchor]] = node
    untouched = previous.keys() - used
    if current.keys() - emitted != untouched:
        raise ValueError("Unpaired output indices differ")
    for leg in untouched:
        leaves[shared + previous[leg]] = finish + current[leg]
    nodes = {n: leaves[old.node_to_input(n)] for n in old.gen_leaves()}
    for node, left, right in old.traverse():
        nodes[node] = join(nodes[left], nodes[right])
    if len(ssa) != len(new.inputs) - 1:
        raise ValueError("Incomplete graft")
    return ct.ContractionTree.from_path(new.inputs, new.output, new.size_dict, ssa_path=ssa)


def cached_score(tree):
    cache = select(tree)
    return score(tree) - (cache.saving if cache else 0)


def select_extension(old, new, wires, orientations=None):
    """Try four endpoint patterns, keeping the admitted incumbent on a tie."""
    best = new if 16 * new.peak_size() <= TENSOR_LIMIT else None
    best_score = cached_score(best) if best is not None else float("inf")
    chosen = None
    count = len(new.inputs) - len(old.inputs)
    if orientations is None:
        full = (1 << max(0, count)) - 1
        alternate = sum(1 << i for i in range(0, count, 2))
        orientations = (0, full, alternate, full ^ alternate)
    for mask in dict.fromkeys(orientations):
        try:
            proposed = graft(old, new, wires, mask)
        except ValueError:
            # Changing the attachment endpoint cannot repair an unsupported layer.
            break
        try:
            proposed = reselect(proposed)
        except ValueError:
            continue
        cost = cached_score(proposed)
        if cost < best_score:
            chosen, best, best_score = mask, proposed, cost
    if best is None:
        raise ValueError("No contraction order met the tensor budget")
    return best, chosen


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--orientation", type=lambda v: int(v, 0),
                   help="try this endpoint mask alone alongside the existing order")
    args = p.parse_args()
    old, _, _ = tree_and_arrays(49)
    new, _, _ = tree_and_arrays(53)
    wires = json.loads(EDITOR.read_bytes())["num_qubits"]
    masks = None if args.orientation is None else [args.orientation]
    tree, chosen = select_extension(old, new, wires, masks)
    report = dict(macs=tree.contraction_cost(), writes=tree.total_write(), score=score(tree),
                  cached_score=cached_score(tree), orientation=chosen,
                  slices=tree.nslices, live_bytes=16 * tree.peak_size())
    print(json.dumps(report))
    with args.output.open("x") as f:
        json.dump(dict(path=tree.get_ssa_path(), cuts=list(tree.sliced_inds)), f)


if __name__ == "__main__":
    main()
