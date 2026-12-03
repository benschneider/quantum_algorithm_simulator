# Parity-rank readout with Z and CZ

On December 3, 2026, a 20-qubit circuit mixing Z, CZ and CCZ at parity rank 6 took 0.090 ms with the experimental index and 55.36 ms with Quantsim's automatic grouped solver. Both returned the same ordered shots. In a Clifford-only circuit at the same width and rank, the times were 0.054 and 0.078 ms. At rank 12 the stabilizer solver was faster on every Clifford-only circuit. This experiment targets a complete initial and final Hadamard layer with CX and diagonal sign gates between them.

The [factored parity and CDF follow-up](parity-cdf.md) tests independent components and caches the sampling plan across batches.

## Matched end-to-end measurements

Natural wire order, medians of five fresh processes per cell, decimal MB. Each process authors the same circuit, builds the selected representation, looks up 64 amplitudes, and draws 256 shots. The experimental timings include deriving the sampler's order directly from the circuit or the compressed support. The automatic Clifford path shares one amplitude index across lookup and sampling. The baseline is the production automatic solver. The implementation of the candidate lives in the benchmark crate.

| Circuit | Qubits | Gates | Rank | Automatic (ms) | Rank index (ms) | Peak RSS, automatic / index (MB) |
|---|---:|---:|---:|---:|---:|---:|
| Z + CZ | 12 | 83 | 3 | 0.058 | 0.034 | 2.49 / 2.24 |
| Z + CZ | 12 | 83 | 6 | 0.071 | 0.044 | 2.49 / 2.24 |
| Z + CZ | 12 | 83 | 12 | 0.087 | 0.230 | 2.49 / 2.33 |
| Z + CZ | 20 | 131 | 3 | 0.068 | 0.043 | 2.52 / 2.31 |
| Z + CZ | 20 | 131 | 6 | 0.079 | 0.054 | 2.52 / 2.31 |
| Z + CZ | 20 | 131 | 12 | 0.093 | 0.234 | 2.52 / 2.34 |
| Z + CZ | 48 | 299 | 3 | 0.079 | 0.053 | 2.62 / 2.39 |
| Z + CZ | 48 | 299 | 6 | 0.091 | 0.064 | 2.62 / 2.39 |
| Z + CZ | 48 | 299 | 12 | 0.107 | 0.249 | 2.62 / 2.51 |
| Z + CZ + CCZ | 12 | 83 | 3 | 0.358 | 0.047 | 2.67 / 2.26 |
| Z + CZ + CCZ | 12 | 83 | 6 | 0.430 | 0.067 | 2.67 / 2.26 |
| Z + CZ + CCZ | 12 | 83 | 12 | 0.847 | 0.431 | 2.59 / 2.59 |
| Z + CZ + CCZ | 20 | 131 | 3 | 48.375 | 0.066 | 36.55 / 2.34 |
| Z + CZ + CCZ | 20 | 131 | 6 | 55.362 | 0.090 | 36.55 / 2.36 |
| Z + CZ + CCZ | 20 | 131 | 12 | 71.468 | 0.477 | 36.49 / 2.65 |
| Original mixed CCZ | 20 | 131 | 6 | 55.482 | 0.100 | 36.55 / 2.36 |
| Original disjoint CCZ | 16 | 107 | 15 | 0.110 | 3.122 | 2.52 / 3.24 |

The same method won in both wire orders for every pair. Each family uses 15 phase gates. On the two new families, three are Zs and twelve are CZ or CCZ. The CX network, Hadamard layers, qubit count and gate count are fixed across ranks at each width. The mixed network includes a parity involving all wires. A Z acts outside the nonlinear span when rank is smaller than width. The original disjoint control retains its independent triples. Trials used release Rust, native Arm macOS, one Rayon worker and the decimal 5 GB benchmark guard. [340 timing and memory records](parity-phase-trials.csv)

## What transfers

A Z contributes a sign that is linear in the phase inputs. Its Walsh transform shifts the supported output addresses by XOR, so it adds no dimensions to the table. CZ and CCZ depend on two and three input parities respectively. They share the same binary basis. Their signed coefficients use integer arithmetic and the same power-of-two denominator. [Transform implementation](src/bin/parity_rank/kernel.rs)

For Clifford-only circuits, the support is an affine subspace with equal weights. Sampling its varying physical bits from low to high reproduces the stabilizer random stream. The ordered index also follows the public stabilizer phase convention, making the smallest supported amplitude positive. Six of the 34 cases required a minus sign to convert between the physical circuit amplitude and the public convention. [Clifford sampler](src/bin/parity_rank/clifford.rs)

For ordinary grouped execution, the index tracks the Boolean phase through CX gates to recover when wires join or become separable. It reconstructs factor creation order and the local bit order within each factor. Each factor samples its marginal probabilities with the same random draws as grouped execution, including deterministic spectators. This compatibility path is bounded to 22 wires. The transform itself admits up to 63 wires and rank 16. No phase rotations other than real signs were exercised. [Grouped sampler](src/bin/parity_rank/order.rs)

## Verification

Across 34 cases and seeds 42, 117 and 9124, all **26,112 ordered shots** matched automatic. The maximum absolute complex error over 181,504 comparisons with automatic was **2.14 × 10⁻¹⁵**. The dense complex32 simulator independently checked the physical signs on all 180,224 addresses across the smaller fixtures, with maximum error **5.97 × 10⁻⁸** or less. The 20- and 48-wire checks used 64 probes per case. The 38 fixtures from the [original sweep](parity-rank.md) also reproduced all **29,184 ordered shots**, including the disjoint controls. The benchmark includes nine release tests with an integer forward reference, cancellation and regrouping checks, and 1,800 seeded small-circuit regressions. [New verification](parity-phase-verification.csv) · [Original fixtures replayed](parity-original-order-verification.csv)

The strongest candidate for automatic selection is a low-rank sign phase that would otherwise form a wide grouped factor. Small independent groups remained cheaper to evolve directly. For Clifford inputs, the observed crossover between ranks 6 and 12 applies to this workload of 64 lookups and 256 shots. The experiments establish measured agreement for the seeds above, including the effects of rounding in the baseline.

## Replay

Run from the repository root and choose a fresh output directory.

```sh
bench=docs/benchmarks/entropy-budget
cargo test --release --locked --offline --manifest-path "$bench/Cargo.toml" --bin parity_rank --target-dir target
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --bin parity_rank --target-dir target
python3 "$bench/run-parity-rank.py" target/release/parity_rank target/parity-phase-replay --phase-gates
python3 "$bench/run-parity-rank.py" target/release/parity_rank target/parity-phase-replay --check-original-order
```
