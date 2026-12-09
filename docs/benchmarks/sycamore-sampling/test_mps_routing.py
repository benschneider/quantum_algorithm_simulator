"""Check route permutations with directional gates, physical SWAP and typed readout."""
import unittest

import cirq
import numpy as np

from approx_sample import Chain, dense_state, draws


class RoutingTests(unittest.TestCase):
    def test_logical_order_after_continuing_a_circuit(self):
        wires = cirq.LineQubit.range(6)
        first = [cirq.H(wires[5]), cirq.CNOT(wires[5], wires[0]),
                 cirq.CZ(wires[1], wires[4]), cirq.X(wires[3])]
        second = [cirq.SWAP(wires[3], wires[1]), cirq.CNOT(wires[0], wires[4]),
                  cirq.ry(0.47)(wires[2]), cirq.ISWAP(wires[3], wires[5])]
        circuit = cirq.Circuit(cirq.Moment(op) for op in first + second)
        ideal = cirq.Simulator(dtype=np.complex128).simulate(circuit, qubit_order=wires).final_state_vector
        for mode in ("restore", "retain", "planned"):
            with self.subTest(mode=mode):
                chain = Chain(len(wires), 8, mode)
                for ops in (first, [], second):
                    chain.evolve(wires, (cirq.Moment(op) for op in ops))
                np.testing.assert_allclose(dense_state(chain), ideal, atol=2e-14, rtol=0)

    def test_sampled_columns_remain_in_publication_order(self):
        wires = cirq.LineQubit.range(6)
        ops = [cirq.X(wires[5]), cirq.CNOT(wires[5], wires[1]), cirq.SWAP(wires[1], wires[4])]
        for mode in ("retain", "planned"):
            with self.subTest(mode=mode):
                chain = Chain(len(wires), 2, mode)
                chain.evolve(wires, [cirq.Moment(op) for op in ops])
                shots = draws(chain, np.random.default_rng(1), 16)
                self.assertEqual(shots.tobytes(), b"000011\n" * 16)


if __name__ == "__main__":
    unittest.main()
