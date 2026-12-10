"""Compare backward boundary rows with Cirq's independently constructed dense matrix."""

import unittest

import cirq
import numpy as np

from sparse_boundary_reference import pull_back


class SparseBoundaryTest(unittest.TestCase):
    def test_reversed_operands_and_complex_interference(self):
        q = cirq.LineQubit.range(3)
        circuit = cirq.Circuit(
            cirq.H(q[1]),
            cirq.CNOT(q[2], q[0]),
            cirq.S(q[1]),
            cirq.FSimGate(0.64, -0.38)(q[0], q[2]),
            cirq.H(q[1]),
        )
        exact = circuit.unitary(qubit_order=q[::-1])
        for word in range(8):
            row = pull_back(word, list(circuit))
            actual = [row.get(x, 0) for x in range(8)]
            np.testing.assert_allclose(actual, exact[word], rtol=0, atol=6e-16)
        with self.assertRaisesRegex(ValueError, "support limit"):
            pull_back(0, list(circuit), limit=1)
