"""Small dense controls for sparse merging and symbolic work accounting."""
import unittest

import numpy as np

from sparse_couplers import SparseKernels
from structural_support import Support, merge


class SparseCouplerTests(unittest.TestCase):
    def test_structural_masks_match_exhaustive_products(self):
        rng = np.random.default_rng(7432)
        for _ in range(256):
            ranks = rng.integers(1, 6, size=2)
            k = rng.integers(0, min(ranks) + 1)
            axes = tuple(tuple(rng.choice(rank, k, replace=False)) for rank in ranks)
            supports = []
            full = []
            for rank in ranks:
                shape = (2,) * rank
                mask = rng.integers(0, 2, size=tuple(rng.integers(1, 3, size=rank))).astype(bool)
                supports.append(Support(shape, None if mask.all() else mask))
                full.append(np.broadcast_to(mask, shape).astype(int))
            out, macs, skips = merge(*supports, axes)
            counts = np.tensordot(*full, axes=axes)
            self.assertEqual(counts.shape, out.shape)
            self.assertEqual(counts.sum(), macs - skips)
            np.testing.assert_array_equal(np.broadcast_to(True if out.mask is None else out.mask,
                                                        out.shape), counts != 0)

    def test_tiled_sparse_left_and_right_match_dense(self):
        rng = np.random.default_rng(451)
        gate = np.eye(4, dtype=complex).reshape((2,) * 4)
        wide = rng.integers(-3, 4, size=(512, 2, 128, 2)).astype(complex) + 0.5j
        kernels = SparseKernels()
        for a, b, axes in [(gate, wide, ((3, 2), (1, 3))), (wide, gate, ((1, 3), (3, 2)))]:
            expected = np.tensordot(a, b, axes)
            np.testing.assert_array_equal(kernels.contract(a, b, axes), expected)
        self.assertEqual(kernels.merges, 2)


if __name__ == "__main__":
    unittest.main()
