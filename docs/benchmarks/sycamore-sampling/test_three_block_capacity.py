import itertools
import unittest

import numpy as np

from strip_width import compress_reference, half_matrices
from three_block_capacity import arm_eigensystem, budget_ranks, sequential_tucker, slabs, tucker_score


class ThreeBlockCapacityTests(unittest.TestCase):
    def test_complex_state_against_dense_svd_and_scores(self):
        rng = np.random.default_rng(9872)
        state = rng.normal(size=(4, 5, 6)) + 1j * rng.normal(size=(4, 5, 6))
        state /= np.linalg.norm(state)
        eigen = [arm_eigensystem(state, axis) for axis in range(3)]
        for axis, (weights, _) in enumerate(eigen):
            mat = np.moveaxis(state, axis, 0).reshape(state.shape[axis], -1)
            singular = np.linalg.svd(mat, compute_uv=False)
            np.testing.assert_allclose(weights, singular**2, atol=2e-14, rtol=0)
        for ranks in [(4, 5, 6), (2, 3, 4)]:
            fs, core, retained = sequential_tucker(state, ranks, eigen[0][1])
            dense = np.einsum("ia,jb,kc,abc->ijk", *fs, core)
            streamed = np.concatenate([block for _, block in slabs(fs, core, rows=3)])
            np.testing.assert_allclose(dense, streamed, atol=2e-14, rtol=0)
            # Independent sequential SVD with immediate projection on each arm.
            projected = state
            bases = []
            for axis, rank in enumerate(ranks):
                unfolding = np.moveaxis(projected, axis, 0).reshape(state.shape[axis], -1)
                basis = np.linalg.svd(unfolding, full_matrices=False)[0][:, :rank]
                bases.append(basis)
                projected = np.moveaxis(np.tensordot(basis.conj().T, projected, axes=(1, axis)), 0, axis)
            reference = np.einsum("ia,jb,kc,abc->ijk", *bases, projected / np.linalg.norm(projected))
            np.testing.assert_allclose(dense, reference, atol=2e-14, rtol=0)
            actual = tucker_score(state, fs, core)
            self.assertAlmostEqual(actual["squared_overlap"], abs(np.vdot(state, dense))**2)
            self.assertAlmostEqual(actual["squared_overlap"], retained)
            self.assertAlmostEqual(actual["expected_xeb"], state.size * np.sum(abs(state * dense)**2) - 1)
            if ranks == state.shape:
                np.testing.assert_allclose(dense, state, atol=2e-14, rtol=0)
            else:
                self.assertLess(retained, 0.9)

    def test_rank_deficient_tall_tt_split_preserves_product_state(self):
        rng = np.random.default_rng(232)
        dims = (4, 16, 4, 2)
        dense = np.array([1 + 0j])
        for d in dims:
            vector = rng.normal(size=d) + 1j * rng.normal(size=d)
            dense = np.kron(dense, vector / np.linalg.norm(vector))
        sites = compress_reference(dense, dims, 3)
        left, right = half_matrices(sites)
        np.testing.assert_allclose((left @ right).ravel(), dense, rtol=0, atol=2e-14)
        for site in sites[:-1]:
            matrix = site.reshape(-1, site.shape[2])
            np.testing.assert_allclose(matrix.conj().T @ matrix, np.eye(site.shape[2]),
                                       rtol=0, atol=2e-14)

    def test_best_ceiling_within_budget_matches_exhaustive_search(self):
        dims = (4, 5, 6)
        masses = [np.cumsum(np.arange(n, 0, -1) / (n * (n + 1) / 2)) for n in dims]
        budget = 4*2 + 5*3 + 6*4 + 2*3*4
        exact, best = budget_ranks(masses, budget)
        options = []
        for ranks in itertools.product(*(range(1, n+1) for n in dims)):
            count = sum(d*k for d, k in zip(dims, ranks)) + np.prod(ranks)
            if count <= budget:
                options.append((min(m[k-1] for m, k in zip(masses, ranks)), count, ranks))
        self.assertEqual(exact, max(x for x in options if x[1] == budget))
        self.assertEqual(best, max(options))


if __name__ == "__main__":
    unittest.main()
