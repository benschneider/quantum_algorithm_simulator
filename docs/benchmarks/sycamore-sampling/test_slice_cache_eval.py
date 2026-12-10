import unittest

import cotengra as ct
import numpy as np

from slice_cache_eval import evaluate


class SliceCacheTest(unittest.TestCase):
    def test_key_changes_and_independent_rows(self):
        # A trace on leaf 0 forces preprocessing. Non-alphabetical axes on the
        # two output legs ensure that copying a tensor in the wrong order fails.
        terms = ["ibbda", "aki", "ckj", "jd"]
        sizes = dict(i=2, b=3, d=2, a=4, k=3, c=2, j=2)
        tree = ct.ContractionTree.from_path(
            terms, "dc", sizes, ssa_path=[(0, 1), (2, 3), (4, 5)]
        )
        for axis in ("i", "j"):
            tree.remove_ind_(axis)
        rng = np.random.default_rng(311)
        arrays = []
        for term in terms:
            shape = tuple(sizes[axis] for axis in term)
            arrays.append(rng.normal(size=shape) + 1j * rng.normal(size=shape))
        node = next(p for p, _, _ in tree.traverse() if set(tree.get_subgraph(p)) == {0, 1})
        order = [0, 1, 3, 2, 0, 0]
        original, _ = evaluate(tree, arrays, None, order)
        result, hits = evaluate(tree, arrays, node, order)
        self.assertEqual(hits, 3)
        np.testing.assert_array_equal(result, original)
        expected = np.einsum("ibbda,aki,ckj,jd->dc", *arrays)
        np.testing.assert_allclose(sum(result[i] for i in (0, 1, 2, 3)), expected)

        arrays[1] *= 2j
        changed, hits = evaluate(tree, arrays, node, [0])
        self.assertEqual(hits, 0)
        np.testing.assert_allclose(changed[0], original[0] * 2j)
