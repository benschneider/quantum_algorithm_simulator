import unittest

import cirq
import numpy as np

from strip_mps import StripMPS
from strip_width import half_matrices
from strip_window import evolve_windows, refine, squared_overlap, with_cap, window_ranges


def vector(state):
    left, right = half_matrices(state.a)
    return (left @ right).ravel()


class WindowTests(unittest.TestCase):
    def setUp(self):
        self.q = cirq.LineQubit.range(7)
        self.groups = [self.q[:2], self.q[2:3], self.q[3:5], self.q[5:]]
        rng = np.random.RandomState(193)
        self.circuit = cirq.Circuit()
        for _ in range(6):
            for parity in (0, 1):
                self.circuit.append(cirq.Moment(
                    cirq.MatrixGate(cirq.testing.random_unitary(4, random_state=rng))(
                        self.q[i + 1], self.q[i]) for i in range(parity, 6, 2)))

    def test_local_fit_matches_actual_dense_target(self):
        target = StripMPS(self.groups, 16)
        target.evolve(self.circuit, schedule="by-cut")
        ideal = cirq.Simulator(dtype=np.complex128).simulate(
            self.circuit, qubit_order=self.q).final_state_vector
        np.testing.assert_allclose(vector(target), ideal, atol=1e-12, rtol=0)
        kept = with_cap(target, 2)
        kept.round_bonds(2)
        original = squared_overlap(kept, target)
        refine(kept, target)
        np.testing.assert_allclose(vector(target), ideal, atol=1e-12, rtol=0)
        fit = abs(np.vdot(ideal, vector(kept)))**2
        self.assertAlmostEqual(fit, squared_overlap(kept, target))
        self.assertAlmostEqual(np.linalg.norm(vector(kept)), 1.)
        self.assertGreater(fit, original + 1e-5)
        self.assertLessEqual(max(a.shape[-1] for a in kept.a), 2)

    def test_executes_every_gate_and_partial_window(self):
        model, windows = evolve_windows(self.groups, self.circuit, 16, 16, 5, 1)
        ideal = cirq.Simulator(dtype=np.complex128).simulate(
            self.circuit, qubit_order=self.q).final_state_vector
        self.assertEqual([(d['first_moment'], d['last_moment']) for d in windows], [(1, 5), (6, 10), (11, 12)])
        np.testing.assert_allclose(vector(model), ideal, atol=1e-12, rtol=0)
        direct = StripMPS(self.groups, 2)
        direct.evolve(self.circuit, schedule="by-cut")
        capped, _ = evolve_windows(self.groups, self.circuit, 2, 2, 5, 1)
        np.testing.assert_allclose(vector(capped), vector(direct), atol=1e-11, rtol=0)


    def test_crossing_clock_preserves_local_and_partial_moments(self):
        a, b, c, d = self.q[:4]
        circuit = cirq.Circuit(cirq.Moment([op]) for op in
                               (cirq.H(a), cirq.CNOT(a, c), cirq.X(b), cirq.CZ(b, d), cirq.Y(c)))
        groups = [[a, b], [c, d]]
        self.assertEqual(list(window_ranges(groups, circuit, 2, True)), [(0, 4), (4, 5)])
        model, _ = evolve_windows(groups, circuit, 4, 4, 2, 1, count_crossings=True)
        ideal = cirq.Simulator(dtype=np.complex128).simulate(
            circuit, qubit_order=[a, b, c, d]).final_state_vector
        np.testing.assert_allclose(vector(model), ideal, atol=1e-12, rtol=0)
