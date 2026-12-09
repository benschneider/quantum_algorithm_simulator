import unittest

import cirq
import numpy as np

from path_cut_spectrum import weights_across_cut


class PathCutSpectrumTests(unittest.TestCase):
    def test_product_spectrum_with_local_gates(self):
        q = cirq.LineQubit.range(5)
        circuit = cirq.Circuit(cirq.ry(.7)(q[1]), cirq.CNOT(q[2], q[0]),
                               cirq.ISWAP(q[3], q[2])**.54, cirq.CZ(q[4], q[1])**.31,
                               cirq.rx(.6)(q[2]), cirq.CNOT(q[0], q[2]))
        count, actual = weights_across_cut(list(circuit.all_operations()), set(q[:3]))
        self.assertEqual(count, 2)
        u = circuit.unitary(qubit_order=q).reshape(8, 4, 8, 4).transpose(0, 2, 1, 3)
        reference = np.linalg.svd(u.reshape(64, 16), compute_uv=False)**2 / 32.
        np.testing.assert_allclose(actual, reference, rtol=0, atol=1e-13)

    def test_multiple_crossings_in_one_component_declined(self):
        a, b, c = cirq.LineQubit.range(3)
        with self.assertRaises(ValueError):
            weights_across_cut([cirq.CZ(a, b), cirq.CZ(b, c)], {b})
