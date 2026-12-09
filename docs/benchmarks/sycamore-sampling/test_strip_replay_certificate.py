import unittest
import cirq
from strip_replay_certificate import certified_bonds


class ReplayCertificateTest(unittest.TestCase):
    def test_rank_and_admission(self):
        a, b, c, d = cirq.LineQubit.range(4)
        groups = [(a, b), (c, d)]

        def bound(*ops, cap=32):
            return certified_bonds(groups, cirq.Circuit(ops), cap)

        self.assertEqual(bound(cirq.H(a), cirq.CNOT(a, b), cirq.CZ(b, c)), [2])
        self.assertEqual(bound(cirq.SWAP(b, c)), [4])
        self.assertIsNone(bound(cirq.SWAP(b, c), cap=2))
        self.assertIsNone(bound(cirq.measure(a)))
        self.assertIsNone(
            certified_bonds([(a,), (b, c), (d,)], cirq.Circuit(cirq.CZ(a, d)), 4)
        )
