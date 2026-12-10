"""Dense controls for shared outputs, including an idle wire and target order."""

import unittest

import cirq
import numpy as np

from joint_outputs import run


class TestJointOutputs(unittest.TestCase):
    def test_edited_gate_and_reversed_wire_order(self):
        wires = cirq.LineQubit.range(5)
        for theta in [0.19, 1.17]:
            a, b, c, d, e = wires
            circuit = cirq.Circuit(
                cirq.ry(0.8)(a),
                cirq.H(b),
                cirq.X(d),
                cirq.FSimGate(theta=theta, phi=-0.21)(a, b),
                cirq.CNOT(b, c),
                cirq.ry(0.33)(b),
                cirq.CNOT(d, e),
            )
            psi = (
                cirq.Simulator(dtype=np.complex128)
                .simulate(circuit, qubit_order=wires)
                .final_state_vector
            )
            for left, right in [(b, a), (c, e)]:
                axes = [wires.index(q) for q in (left, right)]
                p = abs(psi.reshape((2,) * 5)) ** 2
                expected = np.moveaxis(p, axes, (0, 1)).reshape(4, -1).sum(axis=1)
                row = run(circuit, [left, right], len(circuit))
                for mode in ["closed", "shared"]:
                    np.testing.assert_allclose(row[mode]["p"], expected, atol=1e-12)

    def test_idle_wire_has_an_impossible_condition(self):
        a, b = cirq.LineQubit.range(2)
        circuit = cirq.Circuit(cirq.H(b))
        row = run(circuit, [a, b], 1)
        np.testing.assert_allclose(row["shared"]["p"], [0.5, 0.5, 0, 0])
        self.assertIsNone(row["p_second_if_first_one"])
