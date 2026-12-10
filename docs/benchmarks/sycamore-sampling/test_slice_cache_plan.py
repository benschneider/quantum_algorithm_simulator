import unittest

import cotengra as ct

from slice_cache_plan import ENTRY_BYTES, WRITE_WEIGHT, census, select, slice_order


class SliceCachePlanTest(unittest.TestCase):
    def test_scores_and_order_against_exhaustive_slice_keys(self):
        # Both incidences of b disappear inside the ab,bc merge; the cached
        # value still depends on b. Remove a fourth cut with a fixed projection.
        terms = ["ab", "bc", "cd", "de", "ef", "fa"]
        tree = ct.ContractionTree.from_path(
            terms, "", dict(a=2, b=3, c=2, d=5, e=2, f=4),
            path=[(0, 1), (0, 1), (0, 1), (0, 1), (0, 1)],
        )
        for key in "bdf":
            tree.remove_ind_(key)
        tree.remove_ind_("a", project=1)
        count = tree.nslices
        self.assertEqual(count, 60)

        # Independently enumerate the projected input selections at each node.
        selections = [tree.slice_key(i) for i in range(count)]
        leaves = {node: [tree.node_to_input(node)] for node in tree.gen_leaves()}
        accumulated = {node: (0, 0) for node in leaves}
        expected_ideal_macs = expected_ideal_writes = 0
        candidates = []
        for node, left, right in tree.traverse():
            leaves[node] = leaves[left] + leaves[right]
            indices = [ix for i in leaves[node] for ix in terms[i] if ix in selections[0]]
            keys = [tuple(s[ix] for ix in indices) for s in selections]
            misses = len(set(keys))
            if set(leaves[node]) == {0, 1}:
                self.assertEqual(misses, 3)
            hits = count - misses
            macs, writes = tree.get_flops(node), tree.get_size(node)
            expected_ideal_macs += hits * macs
            expected_ideal_writes += hits * writes
            subtree_macs = macs + accumulated[left][0] + accumulated[right][0]
            subtree_writes = writes + accumulated[left][1] + accumulated[right][1]
            accumulated[node] = (subtree_macs, subtree_writes)
            candidates.append(hits * (subtree_macs + WRITE_WEIGHT * subtree_writes))

        choice, ideal_macs, ideal_writes = census(tree)
        self.assertEqual((ideal_macs, ideal_writes), (expected_ideal_macs, expected_ideal_writes))
        self.assertEqual(choice.saving, max(candidates))
        ids = list(slice_order(tree, choice.keys))
        self.assertEqual(sorted(ids), list(range(count)))
        keys = [tuple(selections[i][ix] for ix in choice.keys) for i in ids]
        self.assertEqual(sum(a == b for a, b in zip(keys, keys[1:])), choice.hits)
        self.assertEqual(select(tree, cache_limit=0), None)
        self.assertEqual(select(tree, tensor_limit=tree.peak_size() * ENTRY_BYTES), None)


if __name__ == "__main__":
    unittest.main()
