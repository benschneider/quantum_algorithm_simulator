import unittest

import numpy as np

from tiled_contraction import tiled_dot


class TiledContractionTest(unittest.TestCase):
    def test_matches_complex_reference_with_strides_and_swapped_operands(self):
        rng = np.random.default_rng(615)
        def array(shape):
            return rng.normal(size=shape) + 1j * rng.normal(size=shape)
        a = array((3, 4, 5, 2, 3)).transpose(1, 3, 2, 4, 0)[..., ::-1]
        b = array((2, 5, 3, 4))
        axes = ((2, 4), (1, 2))
        for x, y, arg in [(a, b, axes), (b, a, axes[::-1])]:
            value = tiled_dot(x, y, arg, tile_bytes=160, min_bytes=b.nbytes)
            np.testing.assert_allclose(value, np.tensordot(x, y, arg), rtol=2e-14, atol=1e-13)
