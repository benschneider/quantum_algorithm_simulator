# How much does one broken electron pair buy us?

6 December 2026 · [Sweep](broken_pair.csv) · [Process measurements](broken_pair_runs.csv) · [Selection order and predicted gains](broken_pair_order.csv) · [Independent ceiling checks](broken_pair_check.csv)

## The experiment

Start with the best possible state in the fully paired space. A broken pair occupies two different spatial orbitals, one electron in each. Add one such configuration, let all the coefficients readjust, then repeat. Each added configuration has its own pattern of five doubly occupied orbitals and two singly occupied orbitals. Every configuration in the expanded space has **at most one** broken pair. Adding 64 configurations gives 64 different ways to break a pair.

Use the same STO-3G orbitals, geometries and frozen core as in the [preceding test](MANGANESE.md#connected-phase-layers-and-transfer-to-paired-molecular-orbitals). NaH at 1.89 Å has all electrons active. CuH at 1.46 Å freezes the nine lowest doubly occupied restricted Hartree–Fock orbitals. Both active spaces have 12 electrons in 10 spatial orbitals. There are 210 paired determinants and 44,100 determinants with equal numbers of alpha and beta electrons. Choose five doubled orbitals and two of the remaining five orbitals for the singles. This gives 2,520 spatial patterns. Each admits a singlet and a triplet combination of the two spin arrangements at zero spin projection. The singlet space includes the 210 paired configurations. The triplet space has no fully paired configurations.

**A spin check changes the interpretation.** Equal alpha and beta counts fix the spin projection. Several total spins are possible. The earlier full CI minimum for NaH has total spin zero. The CuH minimum in this model has spin one. A spin-independent Hamiltonian has zero matrix elements between singlets and triplets. Growing a space by its couplings to a paired state therefore explores the singlet sector. For CuH we also start a triplet search at its lowest diagonal energy. The two searches are independent. A spin-specific target must retain its requested spin. For the absolute model minimum compare the lowest energies from each sector. The spin ordering is specific to these integrals, geometry and frozen orbitals. It does not establish the experimental spin ordering of CuH.

## How the ranking works

For the current normalized state ψ of energy E and an unused configuration c, measure the coupling r = ⟨c|H|ψ⟩ and the diagonal cost Δ = ⟨c|H|c⟩ − E. Diagonalizing the two-state matrix gives a predicted energy lowering of √((Δ/2)² + |r|²) − Δ/2. Large coupling and low cost favor a configuration. The subsequent solve can achieve at least this gain because it can also change the old coefficients. The driver checks this bound for the top candidate in each block. This is a greedy selected configuration interaction experiment. A single score cannot anticipate all interactions among several new configurations.

Compare refreshing the scores after every addition, after each block of eight and once at the start. The triplet seed counts toward the budget, so its first block of eight includes seven scored additions. Controls take the lowest diagonal energies or a uniform random permutation without replacement. The triplet diagonal control shares the minimum-diagonal seed with the guided methods. Uniform random samples the entire sector including the seed position. The order CSV stores orbital masks in zero-based active orbital order. The triplet seed has no preceding state, so its coupling and predicted gain fields use zero placeholders.

## What runs where

PySCF generates integrals and applies the active Hamiltonian. SciPy solves the small selected matrices. Quantsim's existing ideal f64 conditional Ry preparation reconstructs each optimized vector in the selected basis, including the signs. The next Hamiltonian application ranks candidates from the reconstructed state. The timed selected solves include this step. This measures the hybrid workflow around the existing engine. The candidate score, basis restriction and eigensolver are in the experiment driver. The production simulator and dispatcher are unchanged. The ideal state preparation uses compact configuration indices. Physical gates on a spin-orbital register, sampling and variational circuit optimization are outside these measurements. The ranking still applies H in a 44,100-element determinant workspace, so the selected dimension alone does not predict process memory at larger orbital counts.

Report the fraction (Epaired − Eselected)/(Epaired − Efull). All global percentages use the original full CI minimum even on the separate triplet branch. The CSV also gives the singlet-relative fraction for singlet states. The entire one-broken-pair space sets a ceiling independent of ranking. Solve it by matrix-free Lanczos from three seeded starts. Check it independently by diagonalizing a dense matrix assembled from Slater–Condon determinant matrix elements. Full CI uses PySCF Davidson and agrees with the [prior two-solver reference](excitation_phase_models.csv). To isolate the lowest singlet, minimize H + 0.25 S² in hartree with Lanczos and verify spin and the unpenalized residual. The positive penalty vanishes for every singlet. We check the sparse S² action against PySCF on a random vector. At every checkpoint check total spin, the Rayleigh quotient and the eigenvector residual in the selected space by full Hamiltonian application. Check the diagonals used in scoring separately for all candidates.

Run in this directory on the same environment as the preceding experiment.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python broken_pair.py
python broken_pair_check.py
```

M1 Max, PySCF 2.10.0, NumPy 2.3.5, SciPy 1.15.2, release Rust bridge. Jobs run sequentially in shuffled order. Use three fresh processes per deterministic method and molecule, five different seeds for uniform random. Timings start with the integrals in memory and include building the candidate space, scoring, solving and state preparation for the selected methods. The full CI comparator times the PySCF solve. Compilation, imports, SCF, integral generation, file loading and final validation are outside the timer. Checkpoints at 1, 8, 32 and 64 are nested. Timing excludes extra intermediate solves used solely for reporting, but earlier checkpoints can warm caches. Peak RSS is the process high-water mark through each checkpoint, including imports and all intermediate solves. The initial high-water mark is in the CSV. The untimed dense validation runs separately. Timing and memory are medians. Different eigensolvers make the ceiling times implementation-specific.

## Results

| Model | Search | Added | Original gap closed | Remaining (mEh) | Runtime (ms) | Peak RSS (MiB) |
|---|---|---:|---:|---:|---:|---:|
| NaH | paired | 0 | 0.00% | 39.775 | 6.0 | 88.2 |
| NaH | adaptive | 64 | 24.43% | 30.059 | 535.7 | 94.5 |
| NaH | batch8 | 1 | 15.37% | 33.663 | 14.3 | 89.6 |
| NaH | batch8 | 8 | 22.53% | 30.815 | 14.3 | 89.8 |
| NaH | batch8 | 32 | 24.12% | 30.182 | 38.1 | 91.2 |
| NaH | batch8 | 64 | 24.43% | 30.059 | 73.3 | 92.5 |
| NaH | frozen | 64 | 24.33% | 30.098 | 15.5 | 90.4 |
| NaH | random | 64 | 0.05% | 39.755 | 7.7 | 90.4 |
| NaH | diagonal | 64 | 18.98% | 32.225 | 8.0 | 90.7 |
| NaH | all | 2520 | 24.48% | 30.039 | 1049.3 | 89.9 |
| NaH | full | — | 100.00% | 0.000 | 118.9 | 97.9 |
| NaH | singlet | — | 100.00% | 0.000 | 1375.7 | 113.5 |
| CuH | paired | 0 | 0.00% | 150.220 | 6.1 | 87.6 |
| CuH | adaptive | 64 | 21.46% | 117.984 | 542.5 | 95.0 |
| CuH | batch8 | 1 | 1.42% | 148.080 | 14.8 | 88.8 |
| CuH | batch8 | 8 | 10.03% | 135.149 | 14.8 | 89.3 |
| CuH | batch8 | 32 | 17.96% | 123.245 | 39.5 | 90.9 |
| CuH | batch8 | 64 | 21.55% | 117.851 | 76.0 | 92.3 |
| CuH | frozen | 64 | 17.91% | 123.320 | 15.8 | 90.7 |
| CuH | random | 64 | 0.23% | 149.868 | 7.8 | 90.3 |
| CuH | diagonal | 64 | 0.54% | 149.407 | 8.2 | 90.0 |
| CuH | all | 2520 | 23.27% | 115.266 | 1860.9 | 89.8 |
| CuH | full | — | 100.00% | 0.000 | 416.4 | 118.5 |
| CuH | singlet | — | 69.20% | 46.268 | 6466.9 | 112.0 |
| CuH | triplet adaptive | 64 | 88.16% | 17.791 | 373.8 | 92.8 |
| CuH | triplet batch8 | 1 | 57.73% | 63.505 | 4.6 | 88.1 |
| CuH | triplet batch8 | 8 | 79.84% | 30.286 | 10.5 | 88.8 |
| CuH | triplet batch8 | 32 | 87.63% | 18.584 | 28.9 | 89.9 |
| CuH | triplet batch8 | 64 | 88.16% | 17.791 | 53.3 | 90.2 |
| CuH | triplet frozen | 64 | 84.41% | 23.415 | 11.1 | 88.8 |
| CuH | triplet diagonal | 64 | 77.14% | 34.338 | 5.0 | 88.1 |
| CuH | triplet random | 64 | -99.44% | 299.591 | 4.9 | 87.9 |
| CuH | triplet all | 2520 | 88.24% | 17.672 | 1708.8 | 89.9 |

## Interpretation

**NaH.** The first selected singlet lowers the energy by 6.11 mEh. It has active orbitals 0–4 doubled and 6 and 9 singly occupied. With 64 additions, refreshing every eight recovers 99.80% of the energy available in the complete one-pair space. A single ranking is within 0.058 mEh of that ceiling in 15.5 ms. The ceiling itself leaves 30.04 mEh to full CI. The independently computed triplet minimum in the one-pair space is higher than the singlet minimum.

**CuH.** In the singlet sector, refreshing every eight recovers 31.14% of the gap to full singlet CI at 64 additions. The full one-pair singlet space recovers 33.62% of that gap. The full singlet lies 46.27 mEh above the full triplet. A separately seeded triplet with active orbitals 3 and 9 singly occupied already closes 57.73% of the original gap. Selection raises this to 88.16% at 64 configurations, leaving 17.79 mEh. The independent dense triplet ceiling is just 0.120 mEh lower. Refreshing every eight takes 53.3 ms versus 373.8 ms for single additions. A search in both spin sectors would incur both costs. The listed triplet times cover that branch alone. Orbital indices describe this particular canonical orbital frame and can change under rotations within degenerate subspaces.

**Does the ranking add value after choosing the spin?** In an additional [100 matched random searches per branch](broken_pair_matched_random.csv), keep the same starting state and total budget of 64. For the CuH triplet, hold the lowest-diagonal seed fixed and draw 63 more configurations uniformly. The median closes 57.73% of the original gap and the best closes 67.82%. Selecting by diagonal energy alone closes 77.14%, and the guided blocks close 88.16%. For NaH and CuH singlets the random medians are 0.028% and 0.186%, with maxima of 15.37% and 6.80%. These are untimed checks with seeds 1800–1899. The unseeded triplet random row in the timing table can be higher in energy than the paired baseline because its space contains no paired state.

**Where to look next.** At the complete one-pair minimum, measure the residual Hψ − Eψ in the omitted determinant space. Two-broken-pair determinants account for 99.58% of its squared norm in the NaH singlet and 98.72% in the CuH triplet. This identifies a promising next candidate pool. The fraction measures coupling strength and cannot predict the fraction of energy recoverable without the diagonal costs and reoptimization. Across 231 timed checkpoints the maximum absolute Rayleigh error was 4.55 × 10⁻¹³ Eh. The independent dense checks agree with all three timed ceilings within 2.28 × 10⁻¹³ Eh.
