import unittest
import numpy as np
from strip_mps import StripMPS
from strip_swap_purity import balanced_swap, evaluate, exact_cut
from strip_width import compress_reference


class SwapPurityTest(unittest.TestCase):
    def test_born_expectation_including_zero_support(self):
        rng = np.random.default_rng(193)
        states = [
            np.array([1, 0, 0, 0], dtype=complex),
            np.array([1, 0, 0, 1j]) / np.sqrt(2),
            rng.normal(size=4) + 1j * rng.normal(size=4),
        ]
        for z in states:
            z = z / np.linalg.norm(z)
            x, y = np.meshgrid(np.arange(4), np.arange(4), indexing="ij")
            f = balanced_swap(z[x] * z[y], z[x ^ ((x ^ y) & 2)] * z[y ^ ((x ^ y) & 2)])
            state = StripMPS(((0,), (1,)), 2)
            state.a = compress_reference(z, [2, 2], 2)
            state.center = 1
            exact = exact_cut(state, [0])["exact_purity"]
            self.assertAlmostEqual((abs(z[x] * z[y]) ** 2 * f).sum(), exact)
            if z[1] == 0:
                self.assertAlmostEqual(exact, 1 if z[-1] == 0 else 0.5)
            estimate = evaluate(state, [0], 4096, 3232)
            self.assertLess(
                abs(estimate["mean_purity"] - exact),
                5 * estimate["standard_error"] + 1e-12,
            )
