import unittest
import numpy as np
from strip_mps import StripMPS
from strip_conditional_purity import conditional_scores, upper_from_bounded_mean
from strip_width import compress_reference


class ConditionalPurityTest(unittest.TestCase):
    def test_dense_all_label_pairs(self):
        rng = np.random.default_rng(337)
        psi = rng.normal(size=64) + 1j * rng.normal(size=64)
        psi /= np.linalg.norm(psi)
        state = StripMPS(((0, 1), (2, 3, 4), (5,)), 64)
        state.a = compress_reference(psi, [4, 8, 2], 64)
        left = [0, 3, 5]
        mat = psi.reshape((2,) * 6).transpose(left + [1, 2, 4]).reshape(8, -1)
        p = np.sum(abs(mat) ** 2, axis=1)
        labels = np.array([(x, y) for x in range(8) for y in range(8)])
        draws = np.zeros((128, 6), dtype=np.uint8)
        draws[:, left] = (labels.T.flatten()[:, None] >> np.array([2, 1, 0])) & 1
        samples = conditional_scores(state, set(left), draws).reshape(8, 8)
        rho = mat @ mat.conj().T
        np.testing.assert_allclose(
            samples, abs(rho) ** 2 / (p[:, None] * p[None, :]), atol=1e-13
        )
        self.assertAlmostEqual(p @ samples @ p, np.linalg.norm(rho) ** 2)
        self.assertAlmostEqual(upper_from_bounded_mean(0, 100), 1 - 0.05**0.01)
        self.assertAlmostEqual(upper_from_bounded_mean(1, 100), 1.0)

    def test_product_and_bell_conditional_states(self):
        draws = np.array(
            [[0, 0], [0, 0], [1, 1], [1, 1], [0, 0], [1, 1], [0, 0], [1, 1]],
            dtype=np.uint8,
        )
        for psi, expected in (
            (np.array([1, 1, 1, 1]) / 2, np.ones(4)),
            (np.array([1, 0, 0, 1j]) / np.sqrt(2.0), np.array([1, 0, 0, 1])),
        ):
            state = StripMPS(((0,), (1,)), 2)
            state.a = compress_reference(psi.astype(complex), [2, 2], 2)
            scores = conditional_scores(state, {0}, draws)
            np.testing.assert_allclose(scores, expected, atol=1e-13)
