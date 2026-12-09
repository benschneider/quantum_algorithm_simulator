import unittest

import cirq
import numpy as np

from strip_window_operator import compile_paths, dense_operator


class WindowOperatorTests(unittest.TestCase):
    def test_disconnected_paths_on_entangled_input(self):
        q = cirq.LineQubit.range(6)
        circuit = cirq.Circuit(cirq.H(q[4]), cirq.CNOT(q[4], q[1]), cirq.Y(q[3])**.37,
                               cirq.ISWAP(q[5], q[2])**.71, cirq.CZ(q[0], q[4])**.31)
        rng = np.random.default_rng(482)
        initial = rng.normal(size=64) + 1j*rng.normal(size=64)
        initial /= np.linalg.norm(initial)
        actual = initial.reshape((2,)*6)
        for wires, mpo in compile_paths(q, circuit):
            axes = tuple(q.index(w) for w in wires)
            front = tuple(range(len(wires)))
            moved = np.moveaxis(actual, axes, front)
            transformed = (dense_operator(mpo) @ moved.reshape(2**len(wires), -1)).reshape(moved.shape)
            actual = np.moveaxis(transformed, front, axes)
        np.testing.assert_allclose(actual.ravel(), circuit.unitary(qubit_order=q) @ initial,
                                   rtol=0, atol=1e-12)

    def test_repeated_and_nonpath_links_declined(self):
        q = cirq.LineQubit.range(4)
        for edges in ([(0, 1), (1, 0)], [(0, 1), (1, 2), (2, 0)], [(0, 1), (0, 2), (0, 3)]):
            circuit = cirq.Circuit(cirq.CZ(q[a], q[b]) for a, b in edges)
            with self.assertRaises(ValueError):
                compile_paths(q, circuit)
