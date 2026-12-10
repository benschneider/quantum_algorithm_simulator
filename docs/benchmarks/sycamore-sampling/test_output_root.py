"""Check grouped output amplitudes, including projections and idle wires."""

from collections import Counter
import unittest

import cirq
import cotengra as ct
import numpy as np

from amplitude_slicing import network
from output_root import root_for_outputs


class OutputAmplitudes(unittest.TestCase):
    def test_two_operands_and_output_fit_at_exact_limit(self):
        closed = ct.ContractionTree.from_path(["i", "i"], "", {"i": 3}, path=[(0, 1)])
        # Operands (2x3, 3x2) and the 2x2 result occupy 16 complex entries.
        rows = ["xi", "iy"]
        self.assertIsNone(root_for_outputs(closed, rows, "xy", 16 * 16 - 1))
        tree = root_for_outputs(closed, rows, "xy", 16 * 16)
        self.assertEqual(tree.peak_size(), 16)

    def test_dense_reference(self):
        # q3 never interacts, q4 has only a rotation, and the last two gates
        # are removable only for particular fixed output bits.
        qubits = cirq.LineQubit.range(5)
        pairs = [
            ("XPow", [0.39], [0], cirq.X**0.39),
            ("YPow", [-0.63], [2], cirq.Y**-0.63),
            (
                "PhasedXPow",
                [0.23, -0.81],
                [1],
                cirq.PhasedXPowGate(phase_exponent=0.23, exponent=-0.81),
            ),
            ("YPow", [0.42], [4], cirq.Y**0.42),
            ("FSim", [-0.7, 0.99], [2, 0], cirq.FSimGate(theta=-0.7, phi=0.99)),
            ("Rz", [0.74], [2], cirq.rz(0.74)),
            ("FSim", [0.56, -0.38], [1, 2], cirq.FSimGate(theta=0.56, phi=-0.38)),
        ]
        editor = {
            "num_qubits": 5,
            "steps": [[{"id": op, "params": p, "qubits": w}] for op, p, w, _ in pairs],
        }
        simulator = cirq.Simulator(dtype=np.complex128)
        circuit = cirq.Circuit(
            g.on(*(qubits[w] for w in wires)) for _, _, wires, g in pairs
        )
        dense = simulator.simulate(circuit, qubit_order=qubits[::-1]).final_state_vector

        for word in range(32):
            for free in ((), (0, 2), (4, 3, 1), tuple(range(5))):
                rows, tensors, factor = network(
                    editor, len(pairs), output_word=word, open_wires=free
                )
                counts = Counter(i for row in rows for i in row)
                keys = sorted(i for i, count in counts.items() if count == 1)
                got = factor * ct.array_contract(tensors, rows, keys, optimize="greedy")
                for bits in np.ndindex(*(2 for _ in free)):
                    index = word
                    for wire, bit in zip(sorted(free), bits):
                        index = (index & ~(1 << wire)) | (bit << wire)
                    self.assertLess(abs(got[bits] - dense[index]), 1e-14)

    def test_sliced_nonbinary_tree_and_cap(self):
        rows = ["i", "ij", "jk", "k"]
        dims = {"i": 3, "j": 2, "k": 4}
        closed = ct.ContractionTree.from_path(
            rows, "", dims, path=[(0, 1), (0, 1), (0, 1)]
        )
        closed.remove_ind_("i")
        rng = np.random.default_rng(611)
        enlarged = ["xi", "ij", "jk", "yk"]
        full_dims = dict(dims, x=2, y=2)
        tensors = []
        for row in enlarged:
            shape = tuple(full_dims[k] for k in row)
            tensors.append(rng.normal(size=shape) + 1j * rng.normal(size=shape))
        root = root_for_outputs(closed, enlarged, "yx", 1 << 20)
        assert root is not None
        self.assertEqual(root.nslices, 3)
        computed = root.contract(tensors, backend="numpy", autojit=False)
        np.testing.assert_allclose(
            computed, np.einsum("xi,ij,jk,yk->yx", *tensors), atol=1e-13
        )
        self.assertIsNone(root_for_outputs(closed, enlarged, "yx", 16))
        with self.assertRaises(ValueError):
            root_for_outputs(closed, ["xk", "ij", "jk", "yi"], "yx", 1 << 20)


if __name__ == "__main__":
    unittest.main()
