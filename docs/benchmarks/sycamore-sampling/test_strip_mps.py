import unittest

import cirq
import numpy as np

from approx_sample import dense_state
from strip_capacity import final_compression
from strip_budget import pilot_plan, tensor_bytes
from strip_mps import StripMPS, pair_fits_split_work


class StripTests(unittest.TestCase):
    def test_both_updates_and_delayed_rounding(self):
        rng = np.random.RandomState(311)
        wires = cirq.LineQubit.range(6)
        groups = [wires[:2], wires[2:5], wires[5:]]
        ops = []
        for _ in range(8):
            for a, b in [(2, 1), (1, 0), (4, 5), (2, 3), (3, 4)]:
                gate = cirq.MatrixGate(cirq.testing.random_unitary(4, random_state=rng))
                ops.append(gate(wires[a], wires[b]))
        circuit = cirq.Circuit(ops)
        ideal = cirq.Simulator(dtype=np.complex128).simulate(circuit, qubit_order=wires).final_state_vector
        rounded = final_compression(ideal, [4, 8, 2], 2)
        for cap in (2, 8):
            states = []
            for kernel in ("expanded", "reduced"):
                model = StripMPS(groups, cap, kernel=kernel)
                model.evolve(circuit)
                state = dense_state(model.to_chain(wires))
                states.append(state)
                if cap == 8:
                    np.testing.assert_allclose(state, ideal, rtol=0, atol=1e-12)
                    model.round_bonds(2)
                    np.testing.assert_allclose(dense_state(model.to_chain(wires)), rounded,
                                               rtol=0, atol=1e-12)
                else:
                    self.assertGreater(model.truncations, 0)
            np.testing.assert_allclose(*states, rtol=0, atol=1e-12)

    def test_budget_follows_two_bell_pairs_swapped_across_one_cut(self):
        wires = cirq.LineQubit.range(8)
        groups = [wires[i:i + 2] for i in range(0, 8, 2)]
        circuit = cirq.Circuit(cirq.H(wires[2]), cirq.H(wires[4]),
                               cirq.CNOT(wires[2], wires[3]), cirq.CNOT(wires[4], wires[5]),
                               cirq.SWAP(wires[3], wires[4]))
        plan = pilot_plan(groups, circuit, 2)
        self.assertEqual(plan["ranks"], [1, 4, 1])
        self.assertLessEqual(plan["planned_payload_bytes"], tensor_bytes([4]*4, [2]*3))
        ideal = cirq.Simulator(dtype=np.complex128).simulate(circuit, qubit_order=wires).final_state_vector
        for kernel in ("reduced", "expanded"):
            model = StripMPS(groups, 4, bond_caps=plan["ranks"], kernel=kernel)
            model.evolve(circuit)
            np.testing.assert_allclose(dense_state(model.to_chain(wires)), ideal, atol=1e-12, rtol=0)
        uniform = StripMPS(groups, 2)
        uniform.evolve(circuit)
        self.assertEqual(plan["uniform_payload_budget"], 768)
        self.assertEqual(model.storage_bytes, 640)
        self.assertEqual(uniform.storage_bytes, 384)
        self.assertAlmostEqual(abs(np.vdot(ideal, dense_state(uniform.to_chain(wires))))**2, 0.5)

    def test_delaying_two_swaps_preserves_entanglement_inside_each_site(self):
        wires = cirq.LineQubit.range(4)
        groups = [wires[:2], wires[2:]]
        a, b, c, d = wires
        circuit = cirq.Circuit(cirq.H(a), cirq.H(c), cirq.CNOT(a, b), cirq.CNOT(c, d),
                               cirq.Moment([cirq.SWAP(a, c), cirq.SWAP(d, b)]))
        ideal = cirq.Simulator(dtype=np.complex128).simulate(circuit, qubit_order=wires).final_state_vector
        for schedule in ("source", "by-cut", "paired", "cost-paired", "rank-paired"):
            model = StripMPS(groups, 1)
            model.evolve(circuit, schedule=schedule)
            actual = dense_state(model.to_chain(wires))
            self.assertEqual(model.splits, 1 if schedule in ("paired", "cost-paired", "rank-paired") else 2)
            if schedule in ("paired", "cost-paired", "rank-paired"):
                np.testing.assert_allclose(actual, ideal, rtol=0, atol=1e-12)
            else:
                self.assertAlmostEqual(abs(np.vdot(ideal, actual))**2, .25)

    def test_joint_update_reversed_complex_gates_and_mixed_cuts(self):
        rng = np.random.RandomState(314)
        wires = cirq.LineQubit.range(8)
        groups = [wires[:3], wires[3:6], wires[6:]]
        def gate(a, b):
            return cirq.MatrixGate(cirq.testing.random_unitary(4, random_state=rng))(wires[a], wires[b])
        # The initial cut repeats after an operation across a different cut.
        circuit = cirq.Circuit(cirq.Moment([gate(4, 2), gate(7, 5), gate(0, 3), cirq.H(wires[1])]),
                               cirq.Moment([gate(5, 2), gate(0, 4), gate(3, 1)]))
        ideal = cirq.Simulator(dtype=np.complex128).simulate(circuit, qubit_order=wires).final_state_vector
        for schedule, splits in (("source", 6), ("by-cut", 6), ("paired", 4)):
            model = StripMPS(groups, 16)
            model.evolve(circuit, schedule=schedule)
            self.assertEqual(model.splits, splits)
            np.testing.assert_allclose(dense_state(model.to_chain(wires)), ideal, rtol=0, atol=1e-12)

    def test_overlapping_iterable_keeps_source_order(self):
        a, b = wires = cirq.LineQubit.range(2)
        sequence = [cirq.CNOT(a, b), cirq.X(a), cirq.CNOT(a, b)]
        model = StripMPS([[a], [b]], 2)
        model.evolve([sequence], schedule="paired")
        np.testing.assert_allclose(dense_state(model.to_chain(wires)), [0, 0, 0, 1], atol=1e-12)
        self.assertEqual(model.splits, 2)


    def test_pair_cost_counts_the_exposed_boundary_dimensions(self):
        self.assertTrue(pair_fits_split_work(4, 1, 4, 1))
        self.assertFalse(pair_fits_split_work(3072, 192, 3072, 192, allow_same_width=True))
        self.assertFalse(pair_fits_split_work(256, 192, 3072, 192))
        self.assertTrue(pair_fits_split_work(256, 192, 3072, 192, allow_same_width=True))
