import unittest

import cirq
import numpy as np

from strip_moving import choose_groups, evolve_moving, regroup
from strip_moving_validate_shots import marginals
from strip_mps import StripMPS
from strip_width import half_matrices


class MovingCutTests(unittest.TestCase):
    def test_entangled_transpose_roundtrip_with_uneven_columns(self):
        q = cirq.GridQubit
        columns = ((q(0, 0), q(1, 0)), (q(0, 1), q(1, 1)), (q(1, 2),))
        rows = ((q(0, 0), q(0, 1)), (q(1, 0), q(1, 1), q(1, 2)))
        a,b,c,d,e = [v for g in columns for v in g]
        circ = cirq.Circuit(cirq.H.on_each(a,b,c,d,e), cirq.CZ(a,c)**.61,
                            cirq.ISWAP(d,b)**.77, cirq.ry(.57)(d), cirq.CNOT(d,e))
        state = StripMPS(columns, 16)
        state.evolve(circ)
        for groups in (rows, columns):
            state, stats = regroup(state, groups, 16)
            self.assertEqual(stats['losses_on_exchange'], 0)
            left,right = half_matrices(state.a)
            ideal = circ.final_state_vector(qubit_order=sum(groups, ()), dtype=np.complex128)
            np.testing.assert_allclose((left @ right).ravel(), ideal, atol=1e-12, rtol=0)
            bitplanes = (abs(ideal)**2).reshape((2,) * 5)
            expected = [np.take(bitplanes, 1, axis=i).sum() for i in reversed(range(5))]
            np.testing.assert_allclose(marginals(state, sum(groups, ())[::-1]), expected,
                                       rtol=0, atol=1e-12)

    def test_switch_only_for_strictly_better_window(self):
        a,b,c,d = cirq.GridQubit.rect(2,2)
        cols, rows = ((a,c),(b,d)), ((a,b),(c,d))
        self.assertEqual(choose_groups((cols,rows), rows, [cirq.Moment(cirq.H(a))]), rows)
        moments = [cirq.Moment(cirq.H(a)), cirq.Moment(cirq.CNOT(a,c))] + [cirq.Moment()]*6
        moments.extend([cirq.Moment(cirq.CNOT(a,b)), cirq.Moment(cirq.ry(.87)(b))])
        state, stats = evolve_moving(cols, moments, 4)
        self.assertEqual(stats['layout_by_window'], ['columns','rows'])
        self.assertEqual(stats['crossing_gates'], 0)
        self.assertEqual(len(stats['conversions']), 2)
        actual = np.matmul(*half_matrices(state.a)).ravel()
        ref = cirq.Circuit(moments).final_state_vector(qubit_order=sum(cols,()), dtype=np.complex128)
        np.testing.assert_allclose(actual,ref,atol=1e-12,rtol=0)
