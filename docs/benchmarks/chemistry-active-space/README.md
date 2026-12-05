# Which configurations matter in a stretched hydrogen chain?

## 2026-12-03 experiment

For linear H₄ and H₆, consider restricting each spatial orbital to either empty or doubly occupied. A qubit can represent that choice. The restriction gives a small variational circuit, and it supplies a physical test of what the compression costs. [Seniority-zero electronic Hamiltonians](https://doi.org/10.1063/1.4942770)

We generated each neutral molecule at uniform nearest-neighbor spacings of 0.8 and 1.6 Å, with fixed nuclei along the z-axis. PySCF 2.10.0 computed the STO-3G integrals in real canonical restricted Hartree–Fock orbitals. All orbitals and electrons of this minimal basis are active. H₄ has four spatial orbitals and two electrons of each spin. H₆ has six spatial orbitals and three electrons of each spin. Full CI uses all 36 or 400 determinants with the specified spin populations. The reference returned a singlet at all four geometries (|⟨S²⟩| < 10⁻⁸). The energies below include nuclear repulsion. [PySCF basis and geometry](https://pyscf.org/user/gto.html) · [PySCF full CI](https://pyscf.org/user/ci.html)

| Chain | Spacing (Å) | Hartree–Fock (Eh) | Quantsim trial (Eh) | Exact paired sector (Eh) | Full CI (Eh) |
|---|---:|---:|---:|---:|---:|
| H₄ | 0.8 | −2.121387 | −2.148735 | −2.148740 | −2.167561 |
| H₄ | 1.6 | −1.772203 | −1.843248 | −1.843825 | −1.967560 |
| H₆ | 0.8 | −3.134612 | −3.163519 | −3.163527 | −3.204412 |
| H₆ | 1.6 | −2.664983 | −2.728645 | −2.728928 | −2.952668 |

Starting from the Hartree–Fock determinant, the circuit mixes each initially occupied orbital with each initially empty orbital once. Each rotation preserves the pair count. CX and Ry gates implement it on the pair qubits. Quantsim evaluates all six or twenty fixed-pair-number addresses in one public amplitude batch per parameter setting. The optimizer reuses the circuit layout, address set and projected Hamiltonian. All four geometries selected the existing `Compact` readout. The circuit takes continuous angles. Its cost here offers no evidence for introducing cut-rank dispatch. [Circuit](paired.rs) · [Energy, timing and checks](results.csv)

The driver evaluates the trial energy with a Hamiltonian compiled directly from spatial one- and two-electron integrals in the paired determinant sector. It separately embeds the same trial into the full determinant basis and applies PySCF’s full electronic Hamiltonian. The two energies agree within 2.7 × 10⁻¹⁵ Eh. Independent two-level determinant rotations reproduce every optimized amplitude within 7.8 × 10⁻⁹. The raw fixed-pair sector norms differ from unity by at most 3.4 × 10⁻¹⁶. Electronic energy and nuclear repulsion are saved separately in the data. [Calculation and verification](run.py)

**Where the accuracy goes.** At stretched H₆, circuit optimization finishes 0.000283 Eh above the lowest possible energy in the paired sector, while the distance to full CI is 0.224023 Eh. Of the squared residual norm ‖(H − E)ψ‖², 99.74% lies on determinants with at least one singly occupied orbital. Changing which configurations the representation can express matters more here than further optimizing the nine pair angles.

As a numerical control, eight full-space Krylov vectors starting from the Quantsim trial reduce the stretched H₆ gap to 0.000250 Eh. This extension uses PySCF Hamiltonian-vector products on all 400 determinants followed by an 8 × 8 Rayleigh–Ritz solve. It measures the value of admitting broken pairs and incurs full-space vector storage. With the same eight vectors, starting from Hartree–Fock gives a 0.000553 Eh gap. The variational seed improves the error by 2.2× at this fixed Krylov depth and uses 361 circuit evaluations to obtain the seed.

## Selecting broken-pair configurations

We started from the same Quantsim trial and added configurations in batches. The first rule ranks omitted determinants by the magnitude of their coupling to the current state, |⟨D|H|ψ⟩|. The control ranks them by their diagonal energy, ⟨D|H|D⟩. Both rules use the same budgets, add both spin-exchanged partners, and reoptimize the expansion coefficients after each batch. Both receive the same molecular inversion symmetry. This reduces the search from 36 to 20 determinants for H₄ and from 400 to 200 for H₆. The harness verifies the symmetry directly against the integrals and checks that energies decrease to the independent full-CI result. [Selection experiment](selected.py) · [PySCF full CI](https://pyscf.org/user/ci.html)

| Chain | Bond spacing | Determinants in even sector | First sampled size below 1 mEh, coupling rule | First sampled size below 1 mEh, diagonal rule |
|---|---:|---:|---:|---:|
| H₄ | 0.8 Å | 20 | 12 | 18 |
| H₄ | 1.6 Å | 20 | 18 | 18 |
| H₆ | 0.8 Å | 200 | 80 | 120 |
| H₆ | 1.6 Å | 200 | 160 | 200 |

At the same budget of 160 determinants, the stretched H₆ gap was 0.2553 mEh under coupling selection and 22.9753 mEh under diagonal selection. Stretching the chain doubled the tested budget needed to cross 1 mEh under the coupling rule. The comparison uses the full-CI result in the same STO-3G basis as its target. Basis-set and real-molecule errors are outside that comparison. The Python/PySCF diagnostic materializes the small reference Hamiltonian to isolate selection quality. Achieving a memory saving in a larger system would require generating connected determinants without assembling that matrix. [All sampled sizes](selected.csv)

![H6 energy error against the selected determinant count](hydrogen-selection.png)

The curves end at the first tested size below 1 mEh. The downward triangle denotes agreement at floating-point precision.

## Replay

Use Python with PySCF 2.10.0, NumPy and SciPy, and the repository’s Rust build dependencies. The recorded run used Python 3.13.2, NumPy 2.3.5 and SciPy 1.15.2 on Apple M1 Max. A persistent native worker handles the repeated circuit evaluations. The reported fit time includes inter-process calls, optimization and the final finite-difference stationarity check. Integral generation and the full-CI reference are outside that timer. The lookup column is the median time inside the public amplitude call in that optimization. The tiny sizes make these descriptive timings.

```sh
python3 docs/benchmarks/chemistry-active-space/run.py /tmp/h-chain.csv /tmp/selected.csv
```

## Generating only connected configurations · December 3, 2026

Can the selection rule run without a full Hamiltonian? For each newly selected determinant, the Rust prototype generates the diagonal and all spin-conserving single and double excitations from the molecular integrals. Python accumulates the reached rows and the sparse columns of the selected determinants. The projected eigensolve and the next round of selection reuse those columns. Only newly admitted columns are generated. [Rust column generator and operator tests](connected.rs) · [Selection and verification](connected_bench.py)

These spin-independent Hamiltonians permit a second reduction. Exchanging all alpha and beta occupations leaves the Hamiltonian invariant, and the paired trial has equal coefficients on exchange partners. The normalized sum of each distinct pair can therefore represent both coefficients throughout the calculation. For a target orbit T, a source orbit S and one source representative s, the reduced matrix entry is sqrt(|S|/|T|) times the sum of H[t,s] over t in T. Keeping both normalization factors preserves couplings to doubly occupied configurations, whose orbits have size one. [PySCF determinant and spin conventions](https://pyscf.org/_modules/pyscf/fci/direct_spin1.html)

| Chain / spacing | Physical determinants retained | Coefficients after spin exchange | Gap to full CI (mEh) | Generated ms / MiB | Generated with spin exchange ms / MiB | PySCF full CI ms / MiB |
|---|---:|---:|---:|---:|---:|---:|
| H₄ / 0.8 Å | 12 | 9 | 0.116 | 3.4 / 85.5 | 3.5 / 85.6 | 0.6 / 84.6 |
| H₄ / 1.6 Å | 18 | 12 | 0.051 | 3.9 / 85.5 | 3.9 / 85.5 | 0.6 / 84.6 |
| H₆ / 0.8 Å | 80 | 50 | 0.465 | 7.2 / 85.4 | 6.8 / 85.7 | 22.7 / 89.4 |
| H₆ / 1.6 Å | 160 | 90 | 0.255 | 11.8 / 85.7 | 10.7 / 85.5 | 21.3 / 89.3 |
| H₈ / 0.8 Å | 560 | 315 | 0.486 | 38.6 / 89.2 | 29.1 / 87.3 | 29.7 / 89.6 |
| H₈ / 1.6 Å | 2,240 | 1,155 | 0.050 | 169.4 / 114.4 | 111.9 / 97.1 | 46.9 / 89.6 |
| H₁₀ / 0.8 Å | 4,032 | 2,142 | 0.392 | 506.9 / 164.4 | 323.6 / 124.2 | 173.8 / 98.8 |
| H₁₀ / 1.6 Å | 4,032 | 2,142 | 23.513 | 526.8 / 160.6 | 319.3 / 122.8 | 483.9 / 100.7 |

The first seven rows show the first sampled size below 1 mEh. Stretched H₁₀ shows the largest sampled budget. Selection runs to predetermined budgets without using the reference energy as a stopping rule. All methods start with the same precomputed integrals. Selection also receives an optimized Quantsim seed. The times include column generation, every preceding selection step and the projected solve. RSS covers the entire fresh process through that checkpoint, with common Python libraries loaded. The separate full-CI column measures time to the converged reference. Four fresh processes per method and case were used through H₈, three at H₁₀, with order rotated, one worker and median reported on Apple M1 Max. [Small and medium trials](connected-trials.csv) · [H₁₀ trials](connected-ten-trials.csv)

For stretched H₈, materializing the old full matrix and doing the same selection took 304.8 ms and 297.4 MiB. The spin-exchange version stored 202,011 sparse entries in place of the original 4,900 × 4,900 matrix, at 111.9 ms and 97.1 MiB. At H₁₀ the 63,504 × 63,504 full matrix alone would occupy 30.05 GiB, above the benchmark's 1 GiB materialization limit. PySCF’s existing direct solver still finished both H₁₀ cases at about 100 MiB. Quantsim seed optimization also cost 969 and 1,122 circuit calls respectively, separate from the readout timings. These data support keeping the refinement experimental. [Seed costs and errors](connected-seeds.csv) · [PySCF full CI](https://pyscf.org/user/ci.html)

Independent checks compared every generated column on H₄ and H₆, and 32 deterministically sampled columns per geometry on H₈ and H₁₀, including entries absent from the generated list. The H₁₀ reference applies the PySCF Hamiltonian to one basis determinant at a time. We separately formed normalized spin-exchange entries using all source and target partners. Maximum entry errors across the eight geometries were 2.14 × 10⁻¹⁴ Eh before folding and 1.07 × 10⁻¹⁴ Eh after. Selected energies with and without folding differed by at most 6.1 × 10⁻¹⁴ Eh across recorded budgets. [Column checks through H₈](connected-checks.csv) · [H₁₀ column checks](connected-ten-checks.csv)

A further control started from Hartree–Fock and solved the paired sector classically using the same generated columns. On H₁₀ at 0.8 Å both preparations reached a 0.392 mEh gap at 4,032 determinants. At 1.6 Å the classical paired seed reached 23.485 mEh and the circuit seed reached 23.513 mEh. For this selection rule, the circuit prepares a verifiable physical trial state, while the classical paired solve can supply an equally effective starting point. [Matched seed comparison](connected-seed-control.csv)

![Measured H10 energy error and peak process memory versus retained determinants](h10-connected.png)

From the repository root, the chemistry environment needs NumPy 2, SciPy and PySCF. The Rust generator only needs the standard library. On Linux the library can be named .so.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd docs/benchmarks/chemistry-active-space
rustc --edition 2021 -O --crate-type cdylib connected.rs -o /tmp/libconnected.dylib
python3 run.py /tmp/chem-seeds.csv --fixtures /tmp/chem-fixtures --widths 4 6 8
python3 connected_bench.py /tmp/chem-fixtures /tmp/libconnected.dylib --verify
python3 connected_bench.py /tmp/chem-fixtures /tmp/libconnected.dylib --trials 4 --output /tmp/chem-trials.csv
python3 run.py /tmp/chem-ten-seeds.csv --fixtures /tmp/chem-ten --widths 10
python3 connected_bench.py /tmp/chem-ten /tmp/libconnected.dylib --verify
python3 connected_bench.py /tmp/chem-ten /tmp/libconnected.dylib --trials 3 --output /tmp/chem-ten-trials.csv
python3 connected_bench.py /tmp/chem-ten /tmp/libconnected.dylib --trials 2 --seed-control --output /tmp/chem-seed-control.csv
```

## Exact decision-diagram sharing in the molecular seed · December 4, 2026

The H₁₀ circuit already represents each doubly occupied spatial orbital with one bit. Five electron pairs in ten orbitals give 252 allowed configurations. We tested whether the **optimized coefficients themselves** offer further sharing. A weighted decision diagram normalizes each pair of child branches by its first nonzero weight, shares identical normalized subtrees, and removes redundant bit tests. The experiment uses exact rational ratios of the binary64 coefficients that Quantsim returned. For each fixture, decoding the diagram reproduced the entire sparse address-to-amplitude mapping exactly, including its zero complement. [Code](decision_sharing.py) · [All 48 cases](decision-sharing.csv)

| H₁₀ seed at either spacing | Nonzero addresses | Distinct magnitudes | Nodes, pair encoding | Nodes, spin partners adjacent | Nodes, spins in separate blocks |
|---|---:|---:|---:|---:|---:|
| Optimized circuit | 252 | 252 | 261 | 531 | 1,593 |
| Equal weights on identical support | 252 | 1 | 35 | 95 | 1,593 |

The pair-encoded diagram still needed 251 distinct nontrivial edge weights for the optimized state. The equal-weight control needed none. This distinguishes compression of the allowed configurations from compression of their values. Continuous rotations retain molecular amplitude information which the fixed-population constraint alone cannot recover. The experiment measures exact structure in the circuit seed. The dot products, broken-pair selection and full-CI energy solve were outside this test. Node counts are representation metrics rather than timings or byte estimates.

After generating the fixtures above, replay from this directory:

```sh
python3 decision_sharing.py /tmp/chem-fixtures/*.npz /tmp/chem-ten/*.npz --output /tmp/chem-sharing.csv
```
