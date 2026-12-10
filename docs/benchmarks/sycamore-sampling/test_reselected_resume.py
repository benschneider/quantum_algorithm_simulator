import argparse
from contextlib import redirect_stdout
import fcntl
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import cotengra as ct
import numpy as np

from reselected_amplitude import evaluate


class ResumableSlicesTest(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.path = Path(work.name) / "slices.jsonl"
        self.tree = ct.ContractionTree.from_path(["ab", "ba"], "", {"a": 2, "b": 2}, path=[(0, 1)])
        self.tree.remove_ind_("a")
        self.tree.remove_ind_("b")
        self.arrays = [np.array([[1j, 2], [3, 4j]]), np.array([[1, 2j], [3j, 4]])]
        loader = patch("slice_cache_plan.tree_and_arrays", return_value=(self.tree, self.arrays, 1))
        self.load = loader.start()
        self.addCleanup(loader.stop)

    def run_to(self, count, depth=53):
        args = argparse.Namespace(depth=depth, plan=Path("test-plan.json"), reference=None,
                                  through_slices=count, indices=None, journal=self.path)
        out = io.StringIO()
        with redirect_stdout(out):
            evaluate(args)
        return json.loads(out.getvalue().splitlines()[-1])

    def test_resume_reports_coverage_and_then_the_exact_sum(self):
        self.assertEqual(self.run_to(1), {"completed_slices": 1, "total_slices": 4})
        self.load.assert_called_with(53, plan_path=Path("test-plan.json"))
        self.assertEqual(self.run_to(3)["completed_slices"], 3)
        before = self.path.read_bytes()
        self.assertEqual(self.run_to(2)["completed_slices"], 3)
        self.assertEqual(self.path.read_bytes(), before)
        with self.assertRaisesRegex(ValueError, "Journal and plan disagree"):
            self.run_to(4, depth=57)
        self.assertEqual(self.path.read_bytes(), before)
        result = self.run_to(None)
        self.assertEqual(complex(*result["amplitude"]), np.einsum("ab,ba->", *self.arrays))
        records = [json.loads(line) for line in self.path.read_text().splitlines()]
        self.assertEqual([r["slice"] for r in records[1:]], list(range(4)))

    def test_recomputes_an_interrupted_last_record(self):
        self.run_to(1)
        with self.path.open("ab") as f:
            f.write(b'{"slice": 1, "amp":')
        self.assertEqual(self.run_to(2)["completed_slices"], 2)
        self.path.write_bytes(self.path.read_bytes().rstrip(b"\n"))
        self.assertEqual(self.run_to(3)["completed_slices"], 3)
        records = [json.loads(line) for line in self.path.read_text().splitlines()]
        self.assertEqual([r["slice"] for r in records[1:]], [0, 1, 2])

    def test_busy_journal_and_invalid_target_are_rejected_without_writes(self):
        with self.assertRaisesRegex(ValueError, "Prefix length"):
            self.run_to(5)
        self.assertFalse(self.path.exists())
        with self.path.open("a") as held:
            fcntl.flock(held, fcntl.LOCK_EX | fcntl.LOCK_NB)
            with self.assertRaisesRegex(RuntimeError, "Another worker"):
                self.run_to(1)
        self.assertEqual(self.path.read_bytes(), b"")
