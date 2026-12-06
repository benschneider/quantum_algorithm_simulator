# How much Krylov history must we keep?

2026-12-05 · We tested two tasks separately. A lower-energy witness is enough to disprove a ground-state claim. Producing an accurate eigenvector requires continued refinement. These trials use classical real symmetric eigensolvers in the benchmark. A native Rust operator applies the spin Hamiltonian. Quantsim prepares each returned signed state for a fresh energy and residual check. Solver selection in the editor and core is unchanged.

## One exact storage reduction

The original search stores all basis vectors Q and their Hamiltonian images HQ, then forms QᵀHQ. When a new image Hqⱼ arrives, orthogonalization already computes its overlaps with all current basis vectors. These are exactly column j of the projected matrix up to row j. Symmetry supplies the other triangle. We can discard Hqⱼ once its orthogonal component has been used to generate the next vector. This preserves the full search space with one large basis array, a small square matrix and scratch vectors. On 500 paired probe cases all accept/reject decisions agreed, with maximum returned energy difference 3.33e−16. This is standard symmetric projection applied to our benchmark.

## What happens if we also discard basis vectors?

A [thick restart](https://doi.org/10.1137/S0895479898334605) rotates the basis into approximate eigenvectors of the projected problem, retains half of them, and continues from the orthogonal residual. We test retaining the lowest half or dividing the retained set between the two ends of the spectrum. The latter helps suppress isolated large eigenvalues in this panel. The rotation uses 1,024-row blocks to bound scratch. Two algorithms use a constant number of full vectors. One minimizes over the current vector, its residual and the previous search direction, following the [locally optimal conjugate gradient principle](https://epubs.siam.org/doi/10.1137/S1064827500366124). The other follows Lanczos and carries a normalized direction from successive shifted Schur complements. It tests the smallest eigenvalue in the span of the previous direction and the new Lanczos vector, then stops at the first candidate below threshold. Short recurrences can lose orthogonality. Verification of the actual returned state is essential.

| Stored history | Shallow at 32 | Outliers at 32 | Outliers at 64 | Just over threshold at 64 |
|---|---:|---:|---:|---:|
| Full Q and HQ | 10 | 9 | 10 | 8 |
| Full Q only | 10 | 9 | 10 | 8 |
| Local three-direction search | 9 | 0 | 2 | 5 |
| Streaming pivot | 10 | 5 | 10 | 8 |
| Restart at 8, low | 10 | 0 | 2 | 5 |
| Restart at 8, both ends | 9 | 4 | 8 | 3 |
| Restart at 16, low | 10 | 8 | 10 | 7 |
| Restart at 16, both ends | 10 | 9 | 10 | 7 |

Counts are verified decreases out of ten. Sizes 128 and 512 with seeds 311–315. The [original fixtures](CONVERGENCE.md) are supplemented with diagonal operators with four outliers up to 500, an initial direction orthogonal to the lower eigenspace, a zero operator, and gaps 1% above and below the acceptance threshold of 1e−10. Budgets exclude the initial energy and final verification. All 1,200 unique-ground, degenerate-ground and zero-operator trials rejected a decrease. The deliberately blind start missed every lower state. The streaming pivot can return a barely improved state even where the full basis reaches the minimum. Its search storage is linear in vector length and independent of budget. The full Q method is the safest reduction here. Restart is a trade-off, and no finite probe certifies the ground state.

## Physical control

An 18-wire periodic transverse Ising ring with H = −Σ Jᵢ XᵢXᵢ₊₁ − Σ hᵢ Zᵢ. Couplings and fields are all one or independently drawn from [0.6, 1.4] with seed 311. Start at the all-zero basis state in the even parity sector. Store the full 262,144-component vector. The [free-fermion solution](https://integrable.org/models/transverse-field-ising-chain/) motivates the reference as minus the sum of singular values of the antiperiodic bidiagonal coupling matrix. For both sets of couplings we check the reference and every column of the native operator against an independent tensor-product dense construction at 4, 6 and 8 wires. This test is specific to positive couplings and fields and this boundary condition.

With 64 products on the random ring, stored Q and HQ used 360.4 MiB and 0.946 s, full Q used 228.5 MiB and 0.886 s, and low-16 used 132.4 MiB and 0.431 s. Their residuals were 5.27e−8, 5.27e−8 and 1.55e−7. The local search was fastest at 0.341 s but had a residual of 1.09e−6. Energy agreement alone obscures these differences.

## Matched residual

We stop when the estimated Ritz residual falls to 1e−8, with a cap of 128 products. The estimate is the norm of the next unnormalized basis vector times the magnitude of the final coefficient of the lowest projected eigenvector. In exact arithmetic the prior columns have no component outside the basis. Following a restart their common residual direction is included as the next basis vector. The estimate can drift, so a fresh product on the Quantsim-prepared state must pass the same tolerance. The stored baseline computes extra overlaps to monitor this estimate and forms the full projection at the end. The full Q method reuses the overlaps.

| Basis | Uniform products | Seconds | Peak MiB | Random products | Seconds | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| Q and HQ | 45 | 0.652 | 276.5 | 69 | 1.447 | 381.0 |
| Q only | 45 | 0.444 | 190.6 | 69 | 0.972 | 255.0 |
| Restart at 16, low | 47 | 0.296 | 132.3 | 73 | 0.456 | 132.6 |
| Restart at 16, both ends | 51 | 0.309 | 132.2 | 77 | 0.467 | 132.4 |

Keep Q only when preserving the entire trial space matters. A low-end restart at 16 is promising on these rings, where a few extra operator products are cheaper than repeated scans of a growing basis. It lost detections in the fixed-budget outlier and threshold tests. The two ring instances, including just one disorder realization, give insufficient evidence for a general restart rule. A separate exact reduction is available here because every flip toggles two bits and preserves parity. Testing a basis of reachable configurations would apply to a broader class of XOR operators.

## Reproduction

Use the environment and thread limits in [WATER.md](WATER.md). Run the commands below in this directory.

```sh
python streaming.py > streaming.csv
python spin_search.py > spin_search.csv
python spin_search.py matched > spin_matched.csv
python summarize_streaming.py
```

The [4,000 probe trials](streaming.csv) verify trial energies against known spectral bounds. The [fixed-budget](spin_search.csv) and [matched-target](spin_matched.csv) runs use three fresh processes per cell, shuffled in a fixed order. Tables show medians. Elapsed time is the search loop, including operator products and projections. It excludes startup, operator setup, final tree preparation and verification. Peak is process high-water RSS through search, including the Python environment and setup. Raw data also report peak through verification and high-water RSS before search. The runs use macOS arm64 with CPU thread limits set to one. Numerical tests and timings are local research results. The algorithms and the XOR operator are benchmark code, and the returned vectors are verified via the public ideal preparation API.

The [affine sector experiment](SECTORS.md) reduces the length of every retained vector using the flip masks of the operator.
