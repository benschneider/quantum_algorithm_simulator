"""Check interrupted contraction reuse independently of host timing."""
import itertools
import unittest
from unittest.mock import patch

from probe_select import pilot, reachable_work
from block_select import select_plan
from run import fixture
from shared_tensor import evaluate, network
import numpy as np


class ProbeReuseTest(unittest.TestCase):
    def test_completed_and_partial_queries_resume_bit_exactly(self):
        nodes = network(8, fixture(8, 53, "mixed"))
        addresses = [17, 3, 3, 42, 97, 12, 255, 0, 3, 17, 1]
        _, _, compiled, ranks, visits = select_plan(nodes, addresses, include_visits=True)
        expected = evaluate(nodes, addresses, compiled, True)[0]
        for step, finished in ((10, 8), (2_000_000, 0)):
            with self.subTest(clock_step_ns=step):
                clock = itertools.count(0, step)
                with patch("probe_select.time.perf_counter_ns", side_effect=clock.__next__):
                    _, _, memo, prefix, tasks, _ = pilot(
                        nodes, addresses, compiled, ranks, visits, 800, 800
                    )
                self.assertEqual(len(prefix), finished)
                self.assertGreater(tasks, 0)
                self.assertTrue(any(memo.values()))
                rest = evaluate(nodes, addresses[len(prefix):], compiled, True, memo=memo)[0]
                actual = np.concatenate((np.asarray(prefix, dtype="<c16"), rest))
                np.testing.assert_array_equal(actual.view("u8"), expected.view("u8"))

    def test_precheck_stops_before_an_expensive_dependency(self):
        # The root cannot be reached until its left child has contracted.
        tree = [(0, 1, (), 0), (3, 2, (), 0)]
        self.assertEqual(reachable_work(tree, [30, 1], [1, 200], 3, 100), 0)
        self.assertEqual(reachable_work(tree, [20, 1], [1, 200], 3, 100), 220)


if __name__ == "__main__":
    unittest.main()
