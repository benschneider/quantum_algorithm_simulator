import unittest

import cirq
import numpy as np

from layout_factor_sequential import sequential_factors
from strip_mps import StripMPS
from strip_width import compress_reference, half_matrices


class SequentialProjectionTest(unittest.TestCase):
    def test_dense_svd_and_memory_admission(self):
        q = cirq.LineQubit.range(7)
        groups = (q[:3], q[3:5], q[5:])
        target = ((q[6], q[1]), (q[2], q[4], q[5]), (q[0], q[3]))
        state = StripMPS(groups, 16)
        rng = np.random.default_rng(571)
        for i, g in enumerate(groups):
            v = rng.normal(size=2 ** len(g)) + 1j * rng.normal(size=2 ** len(g))
            state.a[i] = (v / np.linalg.norm(v)).reshape(1, -1, 1)
        exact = np.matmul(*half_matrices(state.a)).reshape((2,) * 7)
        exact = exact.transpose([q.index(w) for g in target for w in g]).ravel()
        for cap in (1, 2, 16):
            got, info = sequential_factors(state, target, cap)
            result = np.matmul(*half_matrices(got.a)).ravel()
            ref = compress_reference(exact, [4, 8, 4], cap)
            want = np.matmul(*half_matrices(ref)).ravel()
            np.testing.assert_allclose(result, want, atol=2e-13, rtol=0)
            self.assertAlmostEqual(
                info["squared_overlap_from_projection"],
                abs(np.vdot(exact, result)) ** 2,
            )
        self.assertIsNone(sequential_factors(state, target, 16, max_bytes=64))
