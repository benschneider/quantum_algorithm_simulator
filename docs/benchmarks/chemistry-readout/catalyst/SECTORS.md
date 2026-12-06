# Store only the addresses the operator can reach

2026-12-05 · The [Krylov storage experiment](STREAMING.md) reduced the number of retained vectors. This experiment reduces the length of every vector, independently of the eigensolver. The public Rust implementation is [PauliSector](../../../../crates/quantsim_core/src/core/pauli_sector.rs). It is opt-in. It also supports in-place complex rotations about restricted Pauli strings.

## The rule

A Pauli string flips the wires marked X or Y. Starting from one basis address, any sequence of these flips gives the initial address XOR a combination of the flip masks. If there are r independent masks, this set has 2ʳ addresses. Gaussian elimination over binary numbers finds r and a systematic basis. With several initial addresses, include their differences from the origin among the generators. The resulting affine sector includes all possible addresses under the terms. Interference, cancellations or other symmetries can make the actual support smaller. This is a computational-basis case of [symmetry reduction](https://arxiv.org/abs/1701.08213).

Write physical address a = o XOR Bc for origin o, basis columns B and compact coordinate c. A Hermitian Pauli with masks x, z has action iᵏ(−1)^(z·a) times address a XOR x, where k counts overlapping X and Z mask bits (Y factors). Solve Bu = x and set v = Bᵀz over the binary field. The restricted masks are u, v. Their overall sign is i^(k−k′)(−1)^(z·o), where k′ counts compact Y factors. Since u·v = x·z modulo two, this factor is real. If x is outside the span, it maps the sector to a disjoint sector. The planner returns None. Such an expectation is zero for a state in the sector. Evolution with the term requires a larger sector. Arbitrary superpositions within the sector and intermediate Pauli rotations retain their complex phases. The minimum inside a sector need not be the global ground energy.

Planning uses wide integer masks and never allocates a state vector. It stores r generators and uses pairwise elimination of pivots. Rank can exceed a machine word. Explicit evolution still needs 2ʳ complex amplitudes, with constant additional scratch per rotation. The caller chooses an allocation budget. At full rank there is no storage advantage. General circuits, changes of symmetry mid-run and the production dispatcher are outside this integration.

## Matched spin searches

Eighteen physical wires, all-zero initial determinant. Entries give median elapsed time for planning, diagonal construction and the search in milliseconds, and process high-water RSS through the search in MiB. Three randomized fresh processes per setting. The split problem uses three independent six-wire rings with nonuniform couplings. The broken case adds −0.4 X₀ to the nonuniform connected ring.

| Ring | Compact wires | Search | Products, both | Full ms | Sector ms | Full MiB | Sector MiB |
|---|---:|---|---:|---:|---:|---:|---:|
| Uniform | 17 | Full history | 45 | 483.1 | 203.2 | 191.1 | 137.9 |
| Uniform | 17 | Restart at 16 | 47 | 304.2 | 146.0 | 133.2 | 108.8 |
| Random | 17 | Full history | 69 | 977.0 | 448.0 | 251.9 | 166.1 |
| Random | 17 | Restart at 16 | 73 | 462.7 | 231.3 | 145.3 | 108.7 |
| Split | 15 | Full history | 48 | 525.1 | 49.5 | 197.4 | 99.6 |
| Split | 15 | Restart at 16 | 51 | 321.4 | 35.1 | 133.1 | 91.6 |
| Broken | 18 | Full history | 81 | 1370.0 | 1377.5 | 273.8 | 279.9 |
| Broken | 18 | Restart at 16 | 87 | 546.3 | 574.0 | 144.2 | 133.3 |

Each independent conserved parity halves the vector length. The physical storage of an individual real vector falls from 2 MiB to 1 MiB on a connected ring or 0.25 MiB on the split problem. Peak RSS includes fixed process costs. The median sector planning time including the Python bridge was 78 µs. Full rank gives identical vectors and computation, with timing and RSS differences subject to noise. We used one disorder seed and one width. The split problem also admits factorization into independent systems, which could save more. We used the same joint solver throughout to isolate the effect of sector reduction.

The [48 trials](sectors.csv) all met the 1e−8 residual target after preparing and lifting the final state and applying the original full operator. The worst residual was 9.22e−9. The largest Euclidean state discrepancy between paired modes was 2.72e−14 after matching the global sign (first replicate per cell). The three symmetry-preserving cases also match the free-fermion energy within 1e−10. The broken case uses the full search and residual as checks, without an independent analytic ground energy. The eigensolver is classical. The native Quantsim planner restricts the terms and its ideal preparation evaluates the final state. Timings exclude process startup and final verification. RSS including verification is recorded separately. CPU thread limits and environment follow [STREAMING.md](STREAMING.md).

## Gate-level check

[Qulacs results](sector_qulacs.csv) cover 25 sequences with nonzero origins, 64 arbitrary angle rotations each, physical widths 8, 12 and 16 and ranks 0, 1, 5, 7 and 8. Each intermediate compact state is expanded and compared with the full Qulacs 0.6.14 complex vector, without adjusting global phase. The maximum Euclidean difference was zero in this run. We negate the angle for Qulacs' positive-exponent convention. For both the gate and spin comparisons, 4,096 identical uniform draws applied to the physical-order cumulative probabilities returned identical addresses per paired case. This checks distribution and ordering with a common sampler. The simulators' internal random generators were not compared. Rust tests independently enumerate all four-wire Pauli strings over selected affine sectors, check generator-order invariance, compare intermediate rotations with a dense reference, exercise invalid inputs and plan 70 independent flips on 257 wires.

## Reproduction

Use the environment in [WATER.md](WATER.md), with NumPy 2 or later. From this directory, run the following with the usual single-thread limits. The second Python environment needs Qulacs and NumPy. The temporary bridge accepts masks up to 64 bits. The Rust planner has no such restriction.

```sh
python sectors.py > sectors.csv
tmp=$(mktemp -d)
python -c 'import sys; from convergence import bridge; bridge(sys.argv[1])' "$tmp"
../../../../target/qulacs-venv/bin/python sector_qulacs.py "$tmp/worker" > sector_qulacs.csv
python summarize_sectors.py
```

The [incremental sector](DYNAMIC.md) appends a compact bit when a symmetry breaks during evolution and supplies a physical-order native sampler.
