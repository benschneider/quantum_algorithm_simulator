import unittest

import cirq
import numpy as np

from strip_mps import StripMPS
from strip_path import apply_path, evolve_paths
from strip_window_operator import compile_paths


def vector(state):
    result = np.ones((1, 1))
    for tensor in state.a:
        result = (result @ tensor.reshape(tensor.shape[0], -1)).reshape(-1, tensor.shape[-1])
    return result.ravel()


class PathApplicationTests(unittest.TestCase):
    def test_entangled_spectators_and_reverse_path(self):
        q = cirq.LineQubit.range(8)
        groups = [q[:1], q[1:3], q[3:5], q[5:7], q[7:]]
        prep = cirq.Circuit(cirq.H.on_each(*q))
        prep.append(cirq.CZ(a, b)**.37 for a, b in zip(q, q[1:]))
        ops = cirq.Circuit(cirq.rx(.32)(q[6]), cirq.CNOT(q[6], q[3]),
                           cirq.ry(-.72)(q[3]), cirq.ISWAP(q[1], q[3])**.7)
        state = StripMPS(groups, 32)
        state.evolve(prep)
        labels, mpo = next((s, m) for s, m in compile_paths(q[::-1], ops) if len(s) == 3)
        self.assertEqual(labels[0], q[6])
        apply_path(state, labels, mpo)
        want = (prep + ops).final_state_vector(qubit_order=q, dtype=np.complex128)
        np.testing.assert_allclose(vector(state), want, rtol=0, atol=2e-13)

    def test_truncated_pairs_keep_schmidt_subspace(self):
        q = cirq.LineQubit.range(4)
        groups = [q[:2], q[2:]]
        circuit = cirq.Circuit(cirq.ry(.63)(q[1]), cirq.CNOT(q[1], q[2]))
        state, info = evolve_paths(groups, circuit, 1)
        expected = np.zeros(16)
        expected[0] = 1
        np.testing.assert_allclose(vector(state), expected, rtol=0, atol=1e-12)
        self.assertEqual(info["gates"], 2)
        self.assertEqual(state.truncations, 1)
        self.assertAlmostEqual(state.max_discarded_weight, np.sin(.63/2)**2)

    def test_compressed_path_matches_independent_dense_svd(self):
        q = cirq.LineQubit.range(8)
        groups = [q[i:i+2] for i in range(0, 8, 2)]
        rng = np.random.default_rng(711)
        prep = cirq.Circuit()
        for _ in range(3):
            prep.append(cirq.ry(rng.normal())(wire) for wire in q)
            prep.append(cirq.ISWAP(a, b)**rng.random() for a, b in zip(q, q[1:]))
        window = cirq.Circuit(cirq.CNOT(q[6], q[5]), cirq.rx(.81)(q[5]),
                              cirq.CZ(q[5], q[3])**.72, cirq.ISWAP(q[3], q[0])**.55)
        state = StripMPS(groups, 16)
        state.evolve(prep)
        state.cap = 2
        state.bond_caps = (2, 2, 2)
        seq, mpo = next((s, m) for s, m in compile_paths(q, window) if len(s) == 4)
        apply_path(state, seq, mpo)
        rest = (prep + window).final_state_vector(qubit_order=q, dtype=np.complex128)
        tail = np.ones((1, 1))
        for _ in range(3):
            u, s, vh = np.linalg.svd(rest.reshape(-1, 4 * len(tail)), full_matrices=False)
            tail = (vh[:2].reshape(-1, len(tail)) @ tail).reshape(2, -1)
            rest = u[:, :2] * s[:2]
        expected = (rest @ tail).ravel()
        expected /= np.linalg.norm(expected)
        np.testing.assert_allclose(vector(state), expected, rtol=0, atol=2e-12)

    def test_mixed_local_and_crossing_windows(self):
        q = cirq.LineQubit.range(6)
        groups = [q[:2], q[2:4], q[4:]]
        local = cirq.Circuit(cirq.H.on_each(*q), cirq.CNOT(q[0], q[1]), cirq.CNOT(q[5], q[4]))
        moments = list(local) + [cirq.Moment()] * (8-len(local))
        moments += list(cirq.Circuit(cirq.ISWAP(q[1], q[2])**.61, cirq.CZ(q[4], q[2])**.49))
        ref = cirq.Circuit(moments).final_state_vector(qubit_order=q, dtype=np.complex128)
        for grouped in (True, False):
            state, stats = evolve_paths(groups, moments, 16, grouped_gates=grouped)
            np.testing.assert_allclose(vector(state), ref, rtol=0, atol=1e-12)
            self.assertEqual(stats["gates"], 10)
