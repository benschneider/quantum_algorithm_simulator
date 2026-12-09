import unittest

import cirq
import numpy as np

from strip_mps import StripMPS
from strip_width import compress_reference, half_matrices


class ExactWindowComparison(unittest.TestCase):
    def test_dense_and_mps_compressors_match_on_the_same_window_target(self):
        qubits = cirq.LineQubit.range(8)
        groups = [qubits[i:i + 2] for i in range(0, 8, 2)]
        dims = [4] * len(groups)
        rng = np.random.default_rng(917)
        target = rng.normal(size=256) + 1j * rng.normal(size=256)
        target /= np.linalg.norm(target)
        state = StripMPS(groups, 16)
        state.a = compress_reference(target, dims, 16)
        state.center = len(groups) - 1
        state.round_bonds(2)
        left, right = half_matrices(state.a)
        expected_left, expected_right = half_matrices(compress_reference(target, dims, 2))
        np.testing.assert_allclose(left @ right, expected_left @ expected_right,
                                   rtol=0., atol=2e-12)
