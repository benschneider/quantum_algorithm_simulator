"""Project a deeper scalar amplitude order onto a prefix, then reprice it."""

import argparse
import json
from pathlib import Path

import cotengra as ct

from amplitude_slicing import EDITOR
from extend_prefix_tree import cached_score
from reselected_amplitude import reselect
from restore_cuts import TENSOR_LIMIT
from slice_cache_plan import tree_and_arrays


def restrict_order(deeper, earlier, wires):
    """Keep shared gate leaves and terminal rows, suppressing empty branches."""
    end = len(earlier.inputs) - wires
    late_end = len(deeper.inputs) - wires
    if wires <= 0 or end < 0 or late_end <= end:
        raise ValueError("Expected an earlier prefix with fixed output wires")
    if earlier.output or deeper.output or earlier.inputs[:end] != deeper.inputs[:end]:
        raise ValueError("Expected a common gate prefix and scalar outputs")
    for tree in (earlier, deeper):
        rows = tree.inputs[-wires:]
        if any(len(row) != 1 for row in rows) or len({row[0] for row in rows}) != wires:
            raise ValueError("Expected distinct fixed output rows in wire order")

    # The network builder emits terminal rows in physical wire order at both
    # depths. Each surviving index below refers to an earlier input tensor.
    leaves = list(range(end)) + [None] * (late_end - end) + list(range(end, end + wires))
    nodes = {n: leaves[deeper.node_to_input(n)] for n in deeper.gen_leaves()}
    merges = []
    for node, left, right in deeper.traverse():
        a, b = nodes[left], nodes[right]
        if a is None:
            nodes[node] = b
        elif b is None:
            nodes[node] = a
        else:
            nodes[node] = len(earlier.inputs) + len(merges)
            merges.append((a, b))
    return ct.ContractionTree.from_path(earlier.inputs, earlier.output, earlier.size_dict,
                                        ssa_path=merges)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("earlier", type=int)
    p.add_argument("deeper", type=int)
    p.add_argument("--earlier-plan", required=True, type=Path)
    p.add_argument("--deeper-plan", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    old = tree_and_arrays(args.earlier, plan_path=args.earlier_plan)[0]
    late = tree_and_arrays(args.deeper, plan_path=args.deeper_plan)[0]
    wires = json.loads(EDITOR.read_bytes())["num_qubits"]
    projected = restrict_order(late, old, wires)
    try:
        trial = reselect(projected)
    except ValueError:
        if old.peak_size() * 16 > TENSOR_LIMIT:
            raise
        chosen = old
        report = dict(selected=False, reason="projected order exceeded tensor budget")
    else:
        better = old.peak_size() * 16 > TENSOR_LIMIT or cached_score(trial) < cached_score(old)
        chosen = trial if better else old
        report = dict(selected=better, trial_slices=trial.nslices,
                      trial_macs=trial.contraction_cost(), trial_score=cached_score(trial),
                      trial_live_bytes=trial.peak_size() * 16)
    print(json.dumps(report))
    with args.output.open("x") as f:
        json.dump(dict(path=chosen.get_ssa_path(), cuts=list(chosen.sliced_inds)), f)


if __name__ == "__main__":
    main()
