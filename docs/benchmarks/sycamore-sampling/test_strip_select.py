import math
import unittest

import cirq
import numpy as np

from strip_mps import StripMPS
from strip_select import Loss, evolve_branch, evolve_select
from strip_width import half_matrices


def represented(state):
    left, right = half_matrices(state.a)
    return (left @ right).ravel()


class LayoutSelectionTests(unittest.TestCase):
    def test_switch_really_preserves_bell_pair_and_logical_order(self):
        a, b, c, d = cirq.GridQubit.rect(2, 2)
        groups = ((a,c), (b,d))
        circuit = cirq.Circuit(cirq.H(a), cirq.CNOT(a,b), cirq.ry(.31)(d))
        for merged in (False, True):
            model, info = evolve_select(groups, circuit, 1, lookahead=merged, factor_prune=True)
            self.assertEqual(info['switches'], 1)
            w, = info['windows']
            self.assertAlmostEqual(w['stay_angle'], math.pi/4)
            self.assertAlmostEqual(w['trial_angle'], 0.)
            reference = circuit.final_state_vector(qubit_order=sum(model.groups, ()), dtype=np.complex128)
            np.testing.assert_allclose(represented(model), reference, atol=1e-12)

    def test_stay_branch_is_intact_after_aborted_switch(self):
        a, b, c, d = cirq.GridQubit.rect(2,2)
        cols = ((a,c), (b,d))
        first = [cirq.Moment(cirq.H(a)), cirq.Moment(cirq.CNOT(a,c))] + [cirq.Moment()]*6
        # A perfect Bell pair would be discarded by the proposed layout;
        # staying discards only a small amount of amplitude on the other cut.
        last = [cirq.Moment(cirq.ry(.14)(b)), cirq.Moment(cirq.CNOT(b,a))]
        for proof in (False, True):
            model, info = evolve_select(cols, first+last, 1, factor_prune=proof)
            expected = StripMPS(cols, 1)
            expected.evolve(first+last, schedule="by-cut")
            np.testing.assert_allclose(represented(model), represented(expected), atol=1e-12)
            self.assertEqual(info['switches'], 0)
            w = info['windows'][-1]
            if proof:
                self.assertIn('spectrum', w['reason'])
                self.assertIsNone(w['trial_angle'])
            else:
                self.assertGreater(w['trial_angle'], w['stay_angle'])

    def test_projection_angle_bounds_distance_to_exact_window(self):
        q = cirq.LineQubit.range(4)
        circuit = cirq.Circuit(cirq.H(q[0]), cirq.ry(.61)(q[1]), cirq.CNOT(q[0],q[1]),
                               cirq.ISWAP(q[1],q[2])**.46, cirq.rx(.32)(q[2]), cirq.CNOT(q[2],q[3]))
        state = StripMPS([[w] for w in q], 1)
        score = Loss()
        evolve_branch(state, circuit, score)
        ref = circuit.final_state_vector(qubit_order=q, dtype=np.complex128)
        angle = math.acos(min(1., abs(np.vdot(ref, represented(state)))))
        self.assertLessEqual(angle, score.angle + 1e-12)
        self.assertEqual(score.count, 3)
