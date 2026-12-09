import unittest

import cirq
import numpy as np

from layout_factor_project import project_factors
from layout_factor_refine import refine_factors
from strip_mps import StripMPS
from strip_width import half_matrices


class FactorRefinementTests(unittest.TestCase):
    def test_refine_against_independent_dense_state(self):
        q = cirq.LineQubit.range(9)
        groups = (q[:3], q[3:6], q[6:])
        circuit = cirq.Circuit()
        for i, (a, b, c) in enumerate(groups):
            circuit.append([cirq.ry(1.31-i*.11)(a), cirq.rx(.64+i*.13)(b), cirq.H(c)])
            circuit.append([cirq.CNOT(a, b), cirq.ISWAP(b, c)**.48, cirq.CZ(a, c)**.77])
        original = StripMPS(groups, 8)
        original.evolve(circuit)
        target = ((q[2], q[6]), (q[0], q[4], q[3]), (q[8], q[1], q[7], q[5]))
        ideal = circuit.final_state_vector(qubit_order=sum(target, ()), dtype=np.complex128)
        for cap in (1, 2, 32):
            state, _ = project_factors(original, target, cap)
            v = np.matmul(*half_matrices(state.a)).ravel()
            result, stats = refine_factors(original, state)
            refined = np.matmul(*half_matrices(result.a)).ravel()
            self.assertAlmostEqual(np.linalg.norm(refined), 1.)
            self.assertAlmostEqual(stats["squared_overlap_before"], abs(np.vdot(ideal, v))**2)
            self.assertAlmostEqual(stats["squared_overlap_after"], abs(np.vdot(ideal, refined))**2)
            self.assertGreaterEqual(stats["squared_overlap_after"]+1e-13, stats["squared_overlap_before"])
            self.assertTrue(all(a.shape[2] <= cap for a in result.a))
            np.testing.assert_allclose(np.matmul(*half_matrices(state.a)).ravel(), v, atol=1e-13, rtol=0)
            self.assertIsNone(refine_factors(original, state, max_bytes=1))

    def test_many_independent_factors_need_no_wide_virtual_indices(self):
        wires = cirq.LineQubit.range(70)
        groups = [(q,) for q in wires]
        state = StripMPS(groups, 1)
        state.evolve(cirq.Circuit(cirq.ry(.64).on_each(*wires)))
        projected, _ = project_factors(state, groups[::-1], 1)
        model, stats = refine_factors(state, projected, max_bytes=1 << 20)
        self.assertEqual(model.groups, groups[::-1])
        self.assertAlmostEqual(stats["squared_overlap_after"], 1., places=12)
