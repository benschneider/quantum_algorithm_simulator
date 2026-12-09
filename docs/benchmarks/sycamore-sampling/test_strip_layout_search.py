import unittest

import cirq
import numpy as np

from hardware_label_readout import amplitudes
from strip_layout_search import address_reference, grid_case, search
from strip_mps import StripMPS


class LayoutSearchTest(unittest.TestCase):
    def test_gate_edits_mixed_control(self):
        wires = cirq.LineQubit.range(8)
        layout = [wires[i] for i in (2, 7, 1, 4, 5, 0, 6, 3)]
        address = np.arange(256, dtype=np.uint64)
        for gate in (cirq.CZ, cirq.FSimGate(0.38, 0.76)):
            c = cirq.Circuit(cirq.Moment(cirq.H(q) for q in wires))
            c += cirq.Circuit(cirq.ry(0.21)(q) for q in wires[:2])
            c += cirq.Circuit(gate(a, b) for a, b in zip(layout, layout[1:]))
            c.append(cirq.H(wires[1]), strategy=cirq.InsertStrategy.NEW)
            plan = search(wires, c, cap=4, max_site=3)
            self.assertIsNotNone(plan)
            model = StripMPS(plan.groups, 4, bond_caps=plan.bonds)
            model.evolve(c, schedule="by-cut")
            dense = (
                cirq.Simulator(dtype=np.complex128)
                .simulate(c, qubit_order=wires[::-1])
                .final_state_vector
            )
            np.testing.assert_allclose(
                amplitudes(model, wires, address, left_is_q0=False), dense, atol=2e-12
            )
            np.testing.assert_allclose(
                address_reference(c, wires, address), dense, atol=2e-12
            )
        self.assertIsNone(search(wires, c, cap=1, max_site=1))
        self.assertIsNone(search(wires, c, cap=4, max_site=3, tensor_bytes=31))
        self.assertIsNone(search(wires, cirq.Circuit(cirq.measure(wires[0]))))

    def test_grid_relabel_preserves_admission(self):
        for seed in (0, 311):
            labels, circuit, _, _ = grid_case(5, "fsim", seed)
            plan = search(sorted(labels), circuit)
            self.assertIsNotNone(plan)
            self.assertLessEqual(max(plan.bonds), 32)
            self.assertEqual(set(q for g in plan.groups for q in g), set(labels))
