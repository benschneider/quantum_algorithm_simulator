import unittest
from collections import Counter

import numpy as np

from batched_strides import _matrix_view, batched_dot


class BatchStridesTest(unittest.TestCase):
    def test_interleaved_axes_broadcast_complex_products(self):
        rng = np.random.default_rng(935)

        def rand(shape):
            return rng.normal(size=shape) + 1j * rng.normal(size=shape)

        # Physical order batch, K1, K2, M1, M2. Permute labels so the
        # physical contraction order and free-axis order both differ.
        a = rand((3, 2, 5, 4, 4)).transpose(4, 2, 0, 3, 1)
        b = rand((6, 5, 2, 3)).transpose(1, 3, 0, 2)
        axes = ((1, 4), (0, 3))
        view, _, _ = _matrix_view(a, axes[0])
        self.assertTrue(np.shares_memory(view, a))
        self.assertEqual(view.shape, (3, 16, 10))
        for x, y, ax in [(a, b, axes), (b, a, axes[::-1])]:
            stats = Counter()
            z = batched_dot(x, y, ax, min_bytes=0, stats=stats)
            np.testing.assert_allclose(z, np.tensordot(x, y, ax), rtol=2e-14, atol=2e-14)
            self.assertEqual(stats['batched_matrices'], 3)

    def test_separated_contracted_axes_decline(self):
        a = np.arange(2 * 8 * 5 * 16).reshape(2, 8, 5, 16).astype(complex)
        b = np.arange(3 * 5 * 2).reshape(3, 5, 2)
        self.assertIsNone(_matrix_view(a, (0, 2)))
        axes = ((0, 2), (2, 1))
        stats = Counter()
        actual = batched_dot(a, b, axes, min_bytes=0, stats=stats)
        np.testing.assert_array_equal(actual, np.tensordot(a, b, axes))
        self.assertFalse(stats)
