"""Place an appended pair tensor along the path between the tensors feeding it."""
import argparse
import json
from pathlib import Path

import cotengra as ct

from amplitude_slicing import EDITOR
from extend_prefix_tree import cached_score, graft
from reselected_amplitude import reselect
from slice_cache_plan import tree_and_arrays


PLACEMENTS = ("junction", "before", "short", "middle", "leaf", "min", "min-cut")


class Junctions:
    def __init__(self, old, new, wires):
        # Use the existing shape checker, including preservation of the old
        # gate indices and disjointness of the new layer's input/output wires.
        graft(old, new, wires)
        self.old = old
        self.new = new
        self.walk = list(old.traverse())
        self.shared = len(old.inputs) - wires
        self.start = len(new.inputs) - wires
        nodes = {old.node_to_input(n): n for n in old.gen_leaves()}
        self.parents = {}
        for n, a, b in self.walk:
            self.parents[a] = self.parents[b] = n
        self.output = {row[0]: self.start + i for i, row in enumerate(new.inputs[self.start:])}
        self.gates = new.inputs[self.shared:self.start]
        self.leaves = {nodes[i]: i for i in range(self.shared)}
        boundary = {row[0] for row in old.inputs[self.shared:]}
        producers = {k: nodes[i] for i, row in enumerate(old.inputs[:self.shared])
                     for k in row if k in boundary}
        for i, (k,) in enumerate(old.inputs[self.shared:], self.shared):
            self.leaves[nodes[i]] = self.output.get(k)
        self.paths = [self.path(producers[c], producers[d]) for _, _, c, d in self.gates]

    def path(self, a, b):
        """Return two arms, each running from a data leaf to their common ancestor."""
        def arm(n):
            chain = [n]
            while n in self.parents:
                n = self.parents[n]
                chain.append(n)
            return chain
        left, right = arm(a), arm(b)
        common = next(n for n in left if n in right)
        return left[:left.index(common) + 1], right[:right.index(common) + 1]

    def ssa(self, placements):
        path = []
        def join(a, b):
            if a is None:
                return b
            if b is None:
                return a
            path.append((a, b))
            return len(self.new.inputs) + len(path) - 1
        extras = {}
        for i, ((a, b, _, _), n) in enumerate(zip(self.gates, placements, strict=True)):
            tensor = join(join(self.shared + i, self.output[a]), self.output[b])
            extras.setdefault(n, []).append(tensor)
        def attach(n, subtree):
            for t in extras.get(n, ()):
                subtree = join(subtree, t)
            return subtree
        nodes = {n: attach(n, i) for n, i in self.leaves.items()}
        for n, a, b in self.walk:
            nodes[n] = attach(n, join(nodes[a], nodes[b]))
        assert len(path) == len(self.new.inputs) - 1
        return path

    def build(self, placements):
        return ct.ContractionTree.from_path(self.new.inputs, self.new.output, self.new.size_dict,
                                            ssa_path=self.ssa(placements))

    def narrowest(self, cuts=()):
        # Identifying both endpoints gives the frontier dimensions while a
        # pair operator lies on their connecting path. Moving it along one
        # arm changes which label crosses the cut, but preserves its dimension.
        alias = {d: c for _, _, c, d in self.gates}
        cuts = set(cuts)
        boundary = {}
        for node, i in self.leaves.items():
            axes = self.new.inputs[i] if i is not None else ()
            legs = set()
            for k in axes:
                if k not in cuts:
                    legs.symmetric_difference_update((alias.get(k, k),))
            boundary[node] = legs
        for n, a, b in self.walk:
            boundary[n] = boundary[a] ^ boundary[b]
        sites = []
        for left, right in self.paths:
            eligible = left[:-1] + right[:-1] or left
            sites.append(min(eligible, key=lambda n: len(boundary[n])))
        return sites

    def placements(self, strategy):
        if strategy not in PLACEMENTS:
            raise ValueError(f"Unknown placement {strategy!r}")
        if strategy in ('min', 'min-cut'):
            return self.narrowest(self.old.sliced_inds if strategy == 'min-cut' else ())
        sites = []
        for i, arms in enumerate(self.paths):
            if strategy == 'junction':
                p = arms[0][-1]
            else:
                arm = min(arms, key=len) if strategy == 'short' else arms[i % 2]
                if strategy == 'before':
                    p = arm[max(0, len(arm) - 2)]
                elif strategy == 'leaf':
                    p = arm[0]
                else:
                    p = arm[(len(arm) - 1) // 2]
            sites.append(p)
        return sites


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', required=True, type=Path)
    args = p.parse_args()
    old, _, _ = tree_and_arrays(49)
    new, _, _ = tree_and_arrays(53)
    j = Junctions(old, new, json.loads(EDITOR.read_bytes())["num_qubits"])
    best = float('inf')
    for name in PLACEMENTS:
        tree = reselect(j.build(j.placements(name)))
        value = cached_score(tree)
        print(name, tree.nslices, tree.contraction_cost(), tree.total_write(), 16 * tree.peak_size(),
              value, flush=True)
        if value < best:
            best = value
            args.output.write_text(json.dumps(dict(path=tree.get_ssa_path(), cuts=list(tree.sliced_inds))))
