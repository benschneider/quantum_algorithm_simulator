"""Compare reorganized contraction trees to independent dense einsum."""

import unittest

import cotengra as ct
import numpy as np

from pair_fusion import fuse_pairs


class TestFusion(unittest.TestCase):
    def test_reuses_shared_axes_with_complex_operands_and_slicing(self):
        # Two gates share one output/input axis, and the third is disjoint
        # from the second. Some legs survive the full contraction.
        labels = ("abcdeh", "abxy", "ycuv", "xdfi")
        output = "heuvfi"
        sizes = {i: 2 for row in labels for i in row}
        rng = np.random.default_rng(4701)
        arrays = [
            rng.normal(size=(2,) * len(row)) + 1j * rng.normal(size=(2,) * len(row))
            for row in labels
        ]
        expected = np.einsum(",".join(labels) + "->" + output, *arrays)
        for cut in (None, "h", "d"):
            tree = ct.ContractionTree.from_path(
                labels, output, sizes, ssa_path=[(0, 1), (4, 2), (5, 3)]
            )
            if cut:
                tree.remove_ind_(cut)
            fused, n = fuse_pairs(tree, 0)
            self.assertEqual(n, 1)
            self.assertEqual(list(tree.sliced_inds), list(fused.sliced_inds))
            np.testing.assert_allclose(
                fused.contract(arrays), expected, rtol=1e-12, atol=1e-12
            )
            unmodified, n = fuse_pairs(tree, 1 << 30)
            self.assertEqual(n, 0)
            np.testing.assert_allclose(
                unmodified.contract(arrays), expected, rtol=1e-12, atol=1e-12
            )
