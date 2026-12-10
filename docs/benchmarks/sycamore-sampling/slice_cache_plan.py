"""Price one retained contraction subtree shared across internal cut assignments."""

import argparse
from dataclasses import asdict, dataclass
from itertools import product
import json
import math
from pathlib import Path

import cotengra as ct

from amplitude_slicing import EDITOR, dimensions, network
from pair_fusion import refine_for_writes
from restore_cuts import TENSOR_LIMIT, WRITE_WEIGHT

HERE = Path(__file__).resolve().parent
ENTRY_BYTES = 16  # complex128


@dataclass(frozen=True)
class Candidate:
    node: int
    keys: tuple
    visits: int
    hits: int
    tensor_bytes: int
    saved_macs: int
    saved_writes: int

    @property
    def saving(self):
        return self.saved_macs + WRITE_WEIGHT * self.saved_writes


def census(tree, *, cache_limit=64 << 20, tensor_limit=TENSOR_LIMIT):
    """Price complete, repeated subtree evaluations under variable cut assignments."""
    base_bytes = ENTRY_BYTES * tree.peak_size()
    remaining = min(cache_limit, tensor_limit - base_bytes)
    cuts = {k: s.size for k, s in tree.sliced_inds.items() if s.project is None}
    totals = {}
    for node in tree.gen_leaves():
        row = tree.inputs[tree.node_to_input(node)]
        totals[node] = (cuts.keys() & set(row), 0, 0)
    best = None
    ideal_macs = ideal_writes = 0
    for node, left, right in tree.traverse():
        a, a_macs, a_writes = totals[left]
        b, b_macs, b_writes = totals[right]
        # Even cuts that have both endpoints inside this subtree affect
        # the value, although they are absent from its remaining tensor axes.
        deps = a | b
        entries = tree.get_size(node)
        macs = a_macs + b_macs + tree.get_flops(node)
        writes = a_writes + b_writes + entries
        totals[node] = (deps, macs, writes)
        visits = math.prod(cuts[key] for key in deps)
        hits = tree.nslices - visits
        # Free, unlimited storage could evaluate each merge once per local
        # key. Charge only this merge, not its descendants, for that ceiling.
        ideal_macs += hits * tree.get_flops(node)
        ideal_writes += hits * entries
        if hits == 0 or entries * ENTRY_BYTES > remaining:
            continue
        choice = Candidate(node, tuple(k for k in cuts if k in deps), visits, hits,
                           entries * ENTRY_BYTES, hits * macs, hits * writes)
        if best is None or (choice.saving, -choice.tensor_bytes) > (best.saving, -best.tensor_bytes):
            best = choice
    return best, ideal_macs, ideal_writes


def select(tree, *, cache_limit=64 << 20, tensor_limit=TENSOR_LIMIT):
    return census(tree, cache_limit=cache_limit, tensor_limit=tensor_limit)[0]


def slice_order(tree, keys):
    """Yield original slice IDs, grouped by the selected subtree's varying cuts."""
    dims = {k: s.size for k, s in tree.sliced_inds.items() if s.project is None}
    keys = tuple(keys)
    if len(set(keys)) != len(keys) or not set(keys) <= dims.keys():
        raise ValueError("Cache keys must be distinct varying cuts")
    order = (*keys, *(k for k in dims if k not in keys))
    stride = 1
    strides = {}
    for k, size in reversed(dims.items()):
        strides[k] = stride
        stride *= size
    for digits in product(*(range(dims[k]) for k in order)):
        yield sum(i * strides[k] for i, k in zip(digits, order))


def tree_and_arrays(depth, plan53=None, *, plan_path=None):
    """Load a supplied order, or the archived control at a known prefix."""
    source = EDITOR.read_bytes()
    terms, arrays, scalar = network(json.loads(source), depth)
    labels = [[ct.get_symbol(i) for i in row] for row in terms]
    if depth == 53 and plan_path is None:
        plan_path = plan53
    if plan_path is None:
        defaults = {45: "next_amplitude_45_tree.json", 49: "reselected-step49-tree.json",
                    53: "slice-cache-step53-tree.json"}
        if depth not in defaults:
            raise ValueError("Supply a contraction plan for this depth")
        path = HERE / defaults[depth]
    else:
        path = Path(plan_path)
    saved = json.loads(path.read_bytes())
    tree = ct.ContractionTree.from_path(labels, "", dimensions(labels), ssa_path=saved["path"])
    if "cuts" in saved:
        cuts = saved["cuts"]
    else:
        # The original search archive records the circuit digest and integer
        # wire-segment labels; subsequent saved trees use cotengra symbols.
        import hashlib
        if saved["depth"] != depth or saved["sha256"] != hashlib.sha256(source).hexdigest():
            raise ValueError("Archived plan belongs to a different circuit or prefix")
        cuts = map(ct.get_symbol, saved["sliced_indices"])
    for cut in cuts:
        tree.remove_ind_(cut)
    if depth == 45 and plan_path is None:
        tree = refine_for_writes(tree, WRITE_WEIGHT)
    return tree, arrays, scalar


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("depth", type=int, choices=(45, 49, 53, 57))
    p.add_argument("--plan", type=Path, help="saved order for this prefix")
    p.add_argument("--plan53", type=Path, help=argparse.SUPPRESS)
    args = p.parse_args()
    t, _, _ = tree_and_arrays(args.depth, args.plan53, plan_path=args.plan)
    candidate, ideal_macs, ideal_writes = census(t)
    print(json.dumps(dict(depth=args.depth, slices=t.nslices, live_bytes=t.peak_size() * ENTRY_BYTES,
                          total_macs=t.contraction_cost(), total_writes=t.total_write(),
                          ideal_saved_macs=ideal_macs, ideal_saved_writes=ideal_writes,
                          candidate=asdict(candidate) if candidate else None)))
