"""Regression checks for native suffix remapping at the amplitude selector boundary."""
from contextlib import redirect_stdout
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

from run import HERE, build, fixture, qulacs_worker
import block_select
import numpy as np


class TerminalReadoutTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.folder = Path(cls.temp.name)
        cls.native = build(cls.folder, HERE / "bulk_handoff.rs", ("num_complex",))

    def inputs(self, ops, queries):
        gates, addresses = self.folder / "circuit", self.folder / "queries"
        gates.write_text("\n".join(ops))
        addresses.write_text("\n".join(map(str, queries)))
        return gates, addresses

    def compare(self, n, ops, queries, depth, mode):
        gates, addresses = self.inputs(ops, queries)
        expected, actual = self.folder / "reference", self.folder / "answer"
        with redirect_stdout(io.StringIO()):
            qulacs_worker(n, gates, str(addresses), expected)
        argv = [str(HERE / "block_select.py"), str(n), str(gates), str(addresses),
                str(actual), mode, str(self.native), str(depth)]
        stream = io.StringIO()
        with patch.object(sys, "argv", argv), redirect_stdout(stream):
            block_select.main()
        route = stream.getvalue().split(",")[0]
        np.testing.assert_allclose(
            np.fromfile(actual, "<c16"), np.fromfile(expected, "<c16"),
            rtol=0, atol=(1e-14 if route == "blocks" else 1e-7),
        )
        return route

    def test_mixed_suffix_preserves_interference_and_duplicate_order(self):
        # The interior X, SWAP and CNOT remain inside the contracted prefix.
        ops = ["H 0", "Ry 1 0.71", "Rz 0 -0.87", "X 1", "SWAP 0 2", "CX 1 0",
               "H 0", "X 2", "CNOT 2 1", "SWAP 0 1", "CX 1 0", "X 0"]
        queries = [6, 0, 1, 2, 3, 4, 5, 6, 7, 0]
        gates, addresses = self.inputs(ops, queries)
        source, _ = block_select.source_queries(self.native, 3, gates, addresses, ops, queries)
        self.assertEqual(source, ops[:7])
        self.assertEqual(self.compare(3, ops, queries, 0, "blocks"), "blocks")
        with patch.object(block_select, "dense_estimate_ms", return_value=0):
            self.assertEqual(self.compare(3, ops, queries, 0, "auto"), "dense")

    def test_affine_handoff_uses_remapped_prefix_and_addresses(self):
        prep = fixture(18, 53, "terminal")
        ops = [*prep, "Ry 0 -0.71", "CNOT 0 1", "X 17", "SWAP 0 17"]
        queries = [1, 0, 131072, 9912, 131072]
        with patch.object(block_select, "dense_estimate_ms", return_value=0):
            self.assertEqual(self.compare(18, ops, queries, len(prep), "auto"), "affine")

    def test_permutation_only_and_wide_addresses(self):
        self.assertEqual(self.compare(3, ["X 0", "CNOT 0 1", "SWAP 0 2"],
                                      [6, 0, 7, 6], 2, "blocks"), "blocks")
        ops = ["X 139", "SWAP 0 139", "CNOT 0 127"]
        queries = [1 | (1 << 127), 0, 1 | (1 << 127)]
        gates, addresses = self.inputs(ops, queries)
        source, mapped = block_select.source_queries(self.native, 140, gates, addresses, ops, queries)
        self.assertEqual((source, mapped), ([], [0, 1 << 139, 0]))


if __name__ == "__main__":
    unittest.main()
