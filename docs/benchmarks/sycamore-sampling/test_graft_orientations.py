import unittest

import cotengra as ct
import numpy as np

from extend_prefix_tree import graft
from graft_orientations import candidate_masks
from restore_cuts import score


def make_tree(terms, path=None):
    sizes = {ix: 2 for term in terms for ix in term}
    if path is None:
        return ct.ContractionTree.from_path(terms, "", sizes, path=[(0, 1)] * (len(terms) - 1))
    return ct.ContractionTree.from_path(terms, "", sizes, ssa_path=path)


class OrientationTests(unittest.TestCase):
    def test_small_cut_network_against_exhaustive_orientations(self):
        terms = ["ab", "cd", "ef", "gh", *"abcdefgh"]
        path = [(6, 11), (0, 4), (12, 10), (9, 7), (15, 3), (13, 2),
                (16, 5), (14, 8), (1, 18), (19, 17), (21, 20)]
        old = make_tree(terms, path)
        old.remove_ind_("f")
        new = make_tree(terms[:4] + ["ijac", "klbd", "mneg", "opfh", *"ijklmnop"])
        costs = []
        for mask in range(16):
            t = graft(old, new, 8, mask)
            t.remove_ind_("f")
            costs.append(score(t))
        masks = candidate_masks(old, new, 8)
        self.assertTrue(masks)
        self.assertLessEqual(len(masks), 4)
        self.assertEqual(costs[masks[0]], min(costs))
        self.assertEqual(masks, candidate_masks(old, new, 8))

        rng = np.random.default_rng(177)
        arrays = [rng.normal(size=(2,) * len(term)) + 1j * rng.normal(size=(2,) * len(term))
                  for term in new.inputs]
        expected = np.einsum(",".join(new.inputs) + "->", *arrays)
        actual = graft(old, new, 8, masks[0]).contract(arrays)
        np.testing.assert_allclose(actual, expected, rtol=3e-14)

        # Supplying a different cut source does not mutate either tree.
        self.assertEqual(candidate_masks(old, new, 8, cut_tree=old), masks)
        self.assertFalse(new.sliced_inds)
        self.assertEqual(tuple(old.sliced_inds), ("f",))

    def test_no_layer_returns_no_candidates(self):
        tree = make_tree(["ab", "a", "b"])
        self.assertEqual(candidate_masks(tree, tree, 2), ())


if __name__ == "__main__":
    unittest.main()
