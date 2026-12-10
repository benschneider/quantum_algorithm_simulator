import unittest

import cotengra as ct
import numpy as np

from exchange_cuts import ENTRY_BYTES, exchanges, optimize, score


class CutExchangeTests(unittest.TestCase):
    def setUp(self):
        self.terms = ["ai", "ib", "bj", "ja"]
        self.dims = dict(a=4, i=3, b=3, j=5)
        self.tree = ct.ContractionTree.from_path(
            self.terms, "", self.dims, path=[(0, 1), (0, 1), (0, 1)]
        )

    def test_ranking_matches_explicit_mixed_radix_cost(self):
        original = self.tree.remove_ind("i")
        ranked = exchanges(original, "j", 12)
        self.assertEqual(set(ranked), {"a", "b"})
        self.assertEqual(ranked, sorted(ranked, key=lambda k: (score(original.remove_ind(k)), k)))

    def test_restoring_extraneous_cuts_preserves_complex_sum(self):
        initial = self.tree.remove_ind("a").remove_ind("j")
        result, _ = optimize(initial, tensor_limit=10000, refine=0)
        self.assertLess(result.nslices, initial.nslices)
        self.assertLessEqual(ENTRY_BYTES * result.peak_size(), 10000)
        rng = np.random.default_rng(901)
        arrays = []
        for term in self.terms:
            shape = tuple(self.dims[i] for i in term)
            arrays.append(rng.normal(size=shape) + 1j * rng.normal(size=shape))
        expect = np.einsum(",".join(self.terms) + "->", *arrays)
        np.testing.assert_allclose(result.contract(arrays), expect, rtol=1e-13)
        with self.assertRaises(ValueError):
            optimize(initial, tensor_limit=1)


if __name__ == "__main__":
    unittest.main()
