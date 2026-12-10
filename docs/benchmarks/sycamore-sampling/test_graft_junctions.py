import unittest

import numpy as np

from graft_junctions import Junctions
from test_extend_prefix_tree import tree


class JunctionGraftTests(unittest.TestCase):
    def test_junction_and_path_preserve_complex_sum(self):
        old = tree(["ab", "cd", "e", "a", "b", "c", "d", "e"])
        new = tree(["ab", "cd", "e", "fgad", "hibc", "f", "i", "h", "g", "e"])
        rng = np.random.default_rng(521)
        data = [rng.normal(size=(2,) * len(row)) + 1j * rng.normal(size=(2,) * len(row))
                for row in new.inputs]
        expected = np.einsum(",".join(new.inputs) + "->", *data)
        j = Junctions(old, new, 5)
        for name in ("junction", "before", "short", "middle", "leaf", "min", "min-cut"):
            with self.subTest(name=name):
                got = j.build(j.placements(name)).contract(data)
                np.testing.assert_allclose(got, expected, rtol=2e-14)

    def test_both_legs_from_same_input(self):
        old = tree(["ab", "a", "b"])
        new = tree(["ab", "cdab", "c", "d"])
        j = Junctions(old, new, 2)
        self.assertEqual(j.placements("min"), j.placements("junction"))
        data = [np.ones((2,) * len(row)) for row in new.inputs]
        self.assertEqual(j.build(j.placements("min")).contract(data), 16)


if __name__ == '__main__':
    unittest.main()
