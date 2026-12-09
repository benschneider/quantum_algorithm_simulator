import unittest

import cirq
import numpy as np

from strip_dimer import choose_pairs, evolve
from strip_width import half_matrices


class StripDimerTests(unittest.TestCase):
    def test_matching_and_ties(self):
        self.assertEqual(choose_pairs([3, 5, 3], (), range(3)), (0, 2))
        self.assertEqual(choose_pairs([3, 5, 3], (), [1]), (1,))
        self.assertEqual(choose_pairs([0, 0, 0], (1,), range(3)), (1,))
        self.assertEqual(choose_pairs([0, 0, 0], (), range(3)), ())

    def test_changing_dimer_amplitudes(self):
        q = cirq.LineQubit.range(5)
        circuit = cirq.Circuit(cirq.H.on_each(*q), cirq.CZ(q[2], q[1])**.73,
                               cirq.ISWAP(q[3], q[2])**.46, cirq.rx(.47)(q[1]),
                               cirq.CNOT(q[3], q[4]))
        model, info = evolve([(x,) for x in q], circuit, 8, window=1)
        self.assertGreater(len(set(map(tuple, info['cuts_by_window']))), 1)
        ref = circuit.final_state_vector(qubit_order=q, dtype=np.complex128)
        left, right = half_matrices(model.a)
        np.testing.assert_allclose((left @ right).ravel(), ref, atol=1e-12, rtol=0.)
        self.assertEqual(model.center, 0)
        self.assertEqual(model.groups, [(x,) for x in q])

    def test_canonical_projection(self):
        a, b, c = cirq.LineQubit.range(3)
        circuit = cirq.Circuit(cirq.ry(.82)(a), cirq.CNOT(a, b), cirq.X(c))
        model, info = evolve([(a,), (b,), (c,)], circuit, 1)
        left, right = half_matrices(model.a)
        expected = np.zeros(8)
        expected[1] = 1
        np.testing.assert_allclose((left @ right).ravel(), expected, rtol=0, atol=1e-12)
        self.assertAlmostEqual(info['max_single_regroup_loss'], np.sin(.82/2)**2)
