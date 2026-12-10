import unittest

import cotengra as ct
import numpy as np

from extend_prefix_tree import cached_score, graft, select_extension


def tree(terms):
    return ct.ContractionTree.from_path(terms, "", {ix: 2 for t in terms for ix in t},
                                         path=[(0, 1)] * (len(terms) - 1))


class PrefixGraftTests(unittest.TestCase):
    def test_restricted_order_keeps_all_earlier_tensors(self):
        from restrict_prefix_tree import restrict_order

        earlier = tree(["ab", "c", "a", "b", "c"])
        later = tree(["ab", "c", "deab", "fgdc", "f", "e", "g"])
        arrays = [np.random.default_rng(i).normal(size=(2,) * len(t)) + 0.5j
                  for i, t in enumerate(earlier.inputs)]
        projected = restrict_order(later, earlier, 3)
        expected = np.einsum(",".join(earlier.inputs) + "->", *arrays)
        np.testing.assert_allclose(projected.contract(arrays), expected, rtol=1e-14)
        with self.assertRaisesRegex(ValueError, "common gate prefix"):
            restrict_order(later, tree(["ba", "c", "a", "b", "c"]), 3)

    def test_two_gates_and_a_spectator_preserve_the_complete_scalar(self):
        old = tree(["ab", "cd", "e", "a", "b", "c", "d", "e"])
        gates = ["fgad", "hibc"]
        new = tree(["ab", "cd", "e", *gates, "f", "i", "h", "g", "e"])
        rng = np.random.default_rng(79)
        arrays = []
        for term in new.inputs:
            shape = (2,) * len(term)
            arrays.append(rng.normal(size=shape) + 1j * rng.normal(size=shape))
        expected = np.einsum(",".join(new.inputs) + "->", *arrays)
        for mask in range(4):
            result = graft(old, new, 5, mask).contract(arrays)
            np.testing.assert_allclose(result, expected, rtol=2e-14)

    def test_selector_preserves_an_incumbent_for_unsupported_layers(self):
        old = tree(["ab", "a", "b"])
        new = tree(["ba", "a", "b"])
        result, orientation = select_extension(old, new, 2)
        self.assertIs(result, new)
        self.assertIsNone(orientation)

    def test_selector_retains_an_equally_good_incumbent(self):
        old = tree(["ab", "a", "b"])
        new = tree(["ab", "cdab", "c", "d"])
        first, _ = select_extension(old, new, 2)
        again, orientation = select_extension(old, first, 2)
        self.assertIs(again, first)
        self.assertIsNone(orientation)
        self.assertLessEqual(cached_score(again), cached_score(new))

    def test_shared_gate_needs_matching_indices(self):
        with self.assertRaisesRegex(ValueError, "Prefix gate indices differ"):
            graft(tree(["ab", "a", "b"]), tree(["ba", "a", "b"]), 2)


if __name__ == "__main__":
    unittest.main()
