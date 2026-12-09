import unittest

import numpy as np

from strip_capacity import final_compression
from strip_width import compress_reference, cut_spectra, half_matrices, score


class WidthChecks(unittest.TestCase):
    def test_metrics_and_cut_limits_match_dense(self):
        dims = (4, 8, 2, 4)
        rng = np.random.default_rng(314)
        ideal = rng.normal(size=np.prod(dims)) + 1j * rng.normal(size=np.prod(dims))
        ideal /= np.linalg.norm(ideal)
        spectra = cut_spectra(ideal, dims, [3, 8])
        for i, cut in enumerate(spectra, 1):
            s = np.linalg.svd(ideal.reshape(np.prod(dims[:i]), -1), compute_uv=False)
            for rank in (3, 8):
                self.assertAlmostEqual(cut["mass"][str(rank)], np.sum(s[:rank]**2))
        for cap in (3, 8, 64):
            sites = compress_reference(ideal, dims, cap)
            left, right = half_matrices(sites)
            dense = final_compression(ideal, dims, cap)
            np.testing.assert_allclose((left @ right).ravel(), dense, atol=1e-12)
            actual = score(ideal, sites)
            self.assertAlmostEqual(actual['squared_overlap'], abs(np.vdot(ideal, dense))**2)
            self.assertAlmostEqual(actual['expected_xeb'], ideal.size * np.dot(abs(ideal)**2, abs(dense)**2) - 1)
