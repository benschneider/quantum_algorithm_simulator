# Native grouped evolution after 0.4.5

The [two-column separability check](../dense-crossover/split-minors.md) later replaced the phase quadrant probe measured here.

On the Apple M1 Max, the grouped route used 31–33% less time on three seeded 22-qubit long-range circuits with one worker. Its full double-precision state, wire order, probabilities and ordered shots matched the tagged release. The comparison uses Quantsim 0.4.5 (`8903fb8`), the working core, Qulacs 0.6.14, Qiskit Aer 0.18.4 and MQT DDSIM 2.7.0. Measured December 3, 2026. [Previous comparison](../comparison-0.4.5/README.md)

## Rotations and CX

Each circuit runs eight rounds of long-range Rx/Ry/CX, reads 256 complex amplitudes and returns three wire probabilities. The 22-qubit compact API chose grouped evolution. The 21-qubit control requests grouped explicitly. Each cell shows median compute milliseconds / whole-process peak RSS in MiB. Timing includes simulator preparation after circuit construction, evolution and the specified readout. RSS includes parsing and the Python runtime for external simulators. The builds used the native release profile. All methods ran sequentially in rotating order with five fresh processes per cell, or three for the 21-qubit control. [One-worker trials and native controls](long-range-trials.csv) · [Eight-worker comparison](eight-workers.csv)

| Qubits | Base seed | Workers | Quantsim 0.4.5 | Updated grouped | Qulacs | Aer statevector |
|---:|---:|---:|---:|---:|---:|---:|
| 21 | 53 | 1 | 754 / 34.9 | 550 / 34.9 | 602 / 47.3 | 635 / 107.8 |
| 22 | 53 | 1 | 1,675 / 83.1 | 1,117 / 83.0 | 1,282 / 79.3 | 1,359 / 140.0 |
| 22 | 103 | 1 | 1,633 / 86.8 | 1,130 / 86.8 | 1,279 / 79.3 | 1,404 / 140.1 |
| 22 | 197 | 1 | 1,918 / 83.8 | 1,319 / 83.8 | 1,281 / 79.3 | 1,366 / 140.2 |
| 22 | 53 | 8 requested | 557 / 83.6 | 475 / 83.6 | 1,281 / 79.3 | 191 / 140.3 |

Aer reported eight parallel state-update workers in the eight-worker comparison. The Qulacs wheel showed no dynamic OpenMP dependency and its eight-thread request produced similar timings to its one-thread setting. Its effective worker count was unverified. The unmodified dense route and editor selector were outside these trials.

The [eight-worker profile](eight-worker-profile.md) breaks down the time spent evolving these circuits. The [repeated-shot benchmark](../grouped-cdf/README.md) measures the cost of preparing the same state once and sampling it repeatedly.

The [follow-up eight-worker comparison](fused-tiles.md) measures the updated normalization path against Aer with gate fusion enabled and disabled. Grouping the normalization work with the gate update brought the seed-53 run to 353 ms.

Applying each division as the next gate loads its inputs reduced the same seed-53 workload to 259 ms. The [successive-gate comparison](successive-gates.md) covers three circuit seeds, peak memory and exact-output checks.

The [normalization and readout comparison](chase-aer.md) measures the subsequent four-lane norm calculation, reuse of tile prefixes, parallel factor joins and wire probability queries. It includes a fusion-width sweep for Aer and a fourth circuit seed held out of tuning.

## Where the time went

Median milliseconds on the 22-qubit seed-53 circuit with one worker. Three separately instrumented runs per build counted work on factors of at least 65,536 amplitudes. The evolution total also includes joins, ordinary split checks, smaller factors and other overhead. [Raw profile](profile.csv)

| Stage | 0.4.5 | Updated |
|---|---:|---:|
| Whole evolution | 1,709 | 1,115 |
| Gate updates on large factors | 389 | 389 |
| Ordered norm sums | 679 | 465 |
| Divide entries by the norm | 156 | 234 |
| Divide and find the split pivot together | 317 | 0 |
| Test for contradictory phases | — | 0.14 |

For large factors with fewer than four native workers, the sum uses blocks of 256 amplitudes. Within one floating-point exponent, increments whose rounding is independent of the incoming mantissa parity can be counted in integer units. Blocks with a tie, an exponent crossing or exceptional values replay the original ordered sum.

Before scanning a large factor for a separable wire, the core checks up to 32 pairs per wire for conflicting phase quadrants. A single complex multiplier cannot reproduce both observed turns. The original split check runs whenever the probes are inconclusive. On seed 53 the shortcut established that no wire could be split on all 64 eligible updates. Together, the two changes leave gate order and normalization precision intact. [Norm implementation](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs) · [Split implementation](../../../crates/quantsim_core/src/core/grouped/split.rs)

## Signed-tree readout

The native Hadamard kernel updates pairs in place and rounds each multiplication before adding or subtracting. The 16-qubit fixture reaches this kernel. The 56-qubit tree exercises the existing conditional readout. All rows query 64 complex amplitudes and sample 256 full-register shots. Nine fresh processes per cell ran with one worker. [Tree trials and evidence hashes](tree-trials.csv)

| Qubits | Wire order | Quantsim 0.4.5, ms | Updated, ms | MQT DDSIM, ms | Peak MiB, updated / DDSIM |
|---:|---|---:|---:|---:|---:|
| 16 | Natural | 3.089 | 2.284 | 2.293 | 4.55 / 78.92 |
| 16 | Shuffled | 3.096 | 2.264 | 2.334 | 4.53 / 78.97 |
| 56 | Natural | 0.224 | 0.220 | — | 2.44 / — |
| 56 | Shuffled | 0.222 | 0.219 | — | 2.41 / — |

## Correctness and replay

Across three 22-qubit fixtures, each of the 12,582,912 distinct complex amplitude entries matched the release bit for bit. This comparison ran with both one and eight workers. Each configuration matched all 66 wire probabilities and their factor orders, and all 9,216 shots in sequence across circuit seeds 53, 103 and 197 and sampling seeds 42, 53 and 314159. The largest amplitude difference from a newly computed Qulacs complex128 reference was 6.52 × 10⁻¹⁰, without phase alignment. All four tree fixtures reproduced the release’s amplitude and shot evidence byte for byte and passed the independent tree checker. [Full-state checks](correctness.csv)

The [replay archive](replay.tar.gz) contains the exact fixtures, measured drivers and full-state verifier. To reproduce on macOS, use a checkout containing the candidate changes and the local v0.4.5 tag. Set up the three Python environments listed in the [release comparison](../comparison-0.4.5/README.md#replay). These commands regenerate the trial CSV files in this directory.

```sh
tar -xzf docs/benchmarks/grouped-norm-split/replay.tar.gz
python3 target/grouped-045-opt/build-replay.py
python3 target/grouped-045-opt/timing.py
python3 target/grouped-045-opt/eight.py
target/qulacs-venv/bin/python target/grouped-045-opt/check.py
```
