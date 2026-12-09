"""Count the multiplications that exact structural zeros can skip on a fixed tree."""
import argparse
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path

import cotengra as ct
import numpy as np

from amplitude_slicing import EDITOR, dimensions, network


@dataclass
class Support:
    shape: tuple
    mask: np.ndarray | None  # None denotes the full Cartesian product.

    @classmethod
    def of(cls, mask):
        return cls(mask.shape, None if mask.all() else mask)

    def permute(self, indices):
        return Support(tuple(self.shape[i] for i in indices),
                       None if self.mask is None else self.mask.transpose(indices))


def merge(a, b, axes):
    la, rb = axes
    left = tuple(i for i in range(len(a.shape)) if i not in la)
    right = tuple(i for i in range(len(b.shape)) if i not in rb)
    shape = tuple(a.shape[i] for i in left) + tuple(b.shape[i] for i in right)
    m = math.prod(a.shape[i] for i in left)
    n = math.prod(b.shape[i] for i in right)
    k = math.prod(a.shape[i] for i in la)
    total = m * n * k
    if a.mask is None and b.mask is None:
        return Support(shape, None), total, 0

    # A mask can be independent of most of a large tensor's indices. Keep
    # those axes singleton and price their multiplicities analytically.
    def mask(node, order):
        if node.mask is None:
            return np.ones((1,) * len(order), dtype=bool)
        return node.mask.transpose(order)

    x = mask(a, (*left, *la))
    y = mask(b, (*right, *rb))
    sx, sy = x.shape[len(left):], y.shape[len(right):]
    both = tuple(j for j in range(len(la)) if sx[j] > 1 and sy[j] > 1)
    unshared_x = tuple(len(left) + j for j in range(len(la)) if j not in both)
    unshared_y = tuple(len(right) + j for j in range(len(rb)) if j not in both)
    counts_x = x.sum(axis=tuple(range(len(left))) + unshared_x)
    counts_y = y.sum(axis=tuple(range(len(right))) + unshared_y)
    copies = (m // math.prod(x.shape[:len(left)])) * (n // math.prod(y.shape[:len(right)]))
    copies *= math.prod(a.shape[la[j]] for j in range(len(la)) if sx[j] == sy[j] == 1)
    allowed = copies * int(np.sum(counts_x * counts_y))

    x = x.any(axis=unshared_x)
    y = y.any(axis=unshared_y)
    mask_shape = x.shape[:len(left)] + y.shape[:len(right)]
    size = math.prod(mask_shape)
    common = math.prod(sx[j] for j in both)
    if x.all():
        pattern = y.reshape(-1, common).any(axis=1).reshape((1,) * len(left) + y.shape[:len(right)])
    elif y.all():
        pattern = x.reshape(-1, common).any(axis=1).reshape(x.shape[:len(left)] + (1,) * len(right))
    else:
        if size * common > 200_000_000 or size > 16_000_000:
            raise ValueError("Boolean probe exceeds its work or storage limit")
        pattern = (x.reshape(-1, common) @ y.reshape(-1, common).T).reshape(mask_shape)
    if pattern.all():
        return Support(shape, None), total, total - allowed
    for i, length in enumerate(pattern.shape):
        if length == 2 and np.array_equal(pattern.take(0, axis=i), pattern.take(1, axis=i)):
            pattern = pattern.take([0], axis=i)
    return Support(shape, pattern), total, total - allowed


def audit(tree, arrays, count=None):
    total = skipped = 0
    largest = (0, 0)
    samples = min(tree.nslices, count) if count else tree.nslices
    if samples > 4096:
        raise ValueError("Select --slice-count for a tree with more than 4096 slices")
    for j in range(samples):
        i = j * (tree.nslices - 1) // max(samples - 1, 1)
        nodes = {j: Support.of(a != 0) for j, a in enumerate(tree.slice_arrays(arrays, i))}
        for out, a, b, tdot, axes, perm in tree.get_contractor().contractions:
            assert tdot and b is not None
            result, dense, zeros = merge(nodes.pop(a), nodes.pop(b), axes)
            nodes[out] = result.permute(perm) if perm else result
            total += dense
            skipped += zeros
            largest = max(largest, (dense, zeros))
    assert total * tree.nslices == int(tree.contraction_cost()) * samples
    return dict(slices=tree.nslices, evaluated_slices=samples, total_macs=total, skippable_macs=skipped,
                largest_merge_macs=largest[0], largest_merge_skippable=largest[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("depth", type=int)
    parser.add_argument("--plan", type=Path, help="Use the saved sliced order. Default is unsliced greedy.")
    parser.add_argument("--uncut", action="store_true", help="Inspect the original tree before slicing")
    parser.add_argument("--slice-count", type=int, help="Inspect this many evenly spaced slice assignments")
    args = parser.parse_args()
    if args.slice_count is not None and args.slice_count < 1:
        parser.error("slice count must be positive")
    data = EDITOR.read_bytes()
    circuit = json.loads(data)
    for relocate in (False, True):
        inp, arrays, _ = network(circuit, args.depth, preserve_couplers=relocate)
        inp = [[ct.get_symbol(i) for i in s] for s in inp]
        if args.plan:
            plan = json.loads(args.plan.read_text())
            assert plan["depth"] == args.depth and plan["sha256"] == hashlib.sha256(data).hexdigest()
            tree = ct.ContractionTree.from_path(inp, "", dimensions(inp), ssa_path=plan["path"])
            for i in ([] if args.uncut else plan["sliced_indices"]):
                tree.remove_ind_(ct.get_symbol(i))
        else:
            tree = ct.GreedyOptimizer(temperature=0).search(inp, "", dimensions(inp))
        print(json.dumps(dict(step=args.depth, relocated=relocate, **audit(tree, arrays, args.slice_count))))
