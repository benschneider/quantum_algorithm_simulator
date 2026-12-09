import unittest

import numpy as np

from layout_row_zip import convert, _zip_site
from strip_mps import StripMPS
from strip_width import compress_reference, half_matrices


class RowZipTest(unittest.TestCase):
    def test_irregular_complex_correlated_permutation(self):
        rng = np.random.default_rng(932)
        for incoming in (((0, 1), (2, 3, 4), (5,)), ((0,), (1, 2), (3,), (4, 5))):
            z = rng.normal(size=64) + 1j * rng.normal(size=64)
            z /= np.linalg.norm(z)
            state = StripMPS(incoming, 64)
            state.a = compress_reference(z, [1 << len(g) for g in incoming], 64)
            state.center = len(incoming) - 1
            for target in (((3, 1), (4, 0, 5), (2,)), ((2, 3, 4, 5, 0, 1),)):
                exact = (
                    z.reshape((2,) * 6)
                    .transpose([q for g in target for q in g])
                    .ravel()
                )
                for cap in (1, 2, 64):
                    out, stats = convert(state, target, cap)
                    actual = (
                        out.a[0].ravel()
                        if len(target) == 1
                        else (np.matmul(*half_matrices(out.a))).ravel()
                    )
                    self.assertAlmostEqual(np.linalg.norm(actual), 1.0)
                    if cap == 64:
                        np.testing.assert_allclose(actual, exact, atol=1e-13, rtol=0)
                    for row in stats["rows"]:
                        self.assertAlmostEqual(
                            row["norm_before_normalization"] ** 2
                            + row["discarded_squared_norm"],
                            1.0,
                        )
                self.assertIsNone(convert(state, target, 64, workspace_bytes=32))

    def test_streamed_projection_accounts_for_loss(self):
        rng = np.random.default_rng(100)

        def rand(shape):
            return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

        carry = rand((8, 8, 9))
        old = rand((8, 55, 24))
        row = rand((9, 2, 24))
        site, residual, loss, streamed = _zip_site(
            carry, old, row, 4, 8 << 20, rng, False
        )
        self.assertTrue(streamed)
        exact = np.einsum("kab,apc,bqd->kpqcd", carry, old, row, optimize=True).reshape(
            880, 576
        )
        represented = site.reshape(880, 4) @ residual.reshape(4, -1)
        np.testing.assert_allclose(
            np.linalg.norm(exact - represented) ** 2, loss, rtol=1e-13
        )
