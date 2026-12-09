import unittest

import cirq
import numpy as np

from hardware_label_readout import amplitudes
from strip_mps import StripMPS


class LabelReadoutTests(unittest.TestCase):
    def test_both_bit_orders_and_duplicates_against_cirq(self):
        a, b, c, d = cirq.LineQubit.range(4)
        s = StripMPS(((d, b), (a, c)), 8)
        circ = cirq.Circuit(
            cirq.H(d), cirq.CNOT(d, a), cirq.ry(0.39)(b), cirq.ISWAP(c, b) ** 0.61
        )
        s.evolve(circ)
        x = np.array([7, 8, 3, 0, 7, 12, 15, 11, 2], dtype=np.uint64)
        for left in (True, False):
            order = [a, b, c, d] if left else [d, c, b, a]
            ref = circ.final_state_vector(qubit_order=order, dtype=np.complex128)
            np.testing.assert_allclose(
                amplitudes(s, [a, b, c, d], x, left_is_q0=left),
                ref[x],
                rtol=0,
                atol=2e-14,
            )
