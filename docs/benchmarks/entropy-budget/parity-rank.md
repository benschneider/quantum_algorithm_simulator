# Terminal Hadamard readout by parity rank

On December 3, 2026, the experimental rank index reduced end-to-end time at 20 qubits from 55.28 ms to 0.053 ms at rank 6 and from 87.32 ms to 6.49 ms at rank 16. At 16 qubits and rank 15, changing the connectivity reversed the outcome. The mixed circuit favored the index by 2.52×. The circuit with disjoint three-wire groups favored automatic execution by 22.4×. Both circuits had 107 gates. Automatic selected grouped execution in every trial.

The [Z/CZ follow-up](parity-phase.md) includes the cost of preserving the native seeded sequence and rechecks the original 38 fixtures.

## End-to-end results

Natural wire order, medians of five fresh processes. The ratio is automatic time divided by rank-index time. Peak RSS is in decimal MB.

| Circuit | Qubits | Gates | Rank | Automatic (ms) | Rank index (ms) | Ratio | Peak RSS, automatic / index |
|---|---:|---:|---:|---:|---:|---:|---:|
| Mixed | 12 | 83 | 3 | 0.355 | 0.036 | 9.73× | 2.61 / 2.21 |
| Mixed | 12 | 83 | 6 | 0.425 | 0.045 | 9.47× | 2.61 / 2.23 |
| Mixed | 12 | 83 | 9 | 0.526 | 0.096 | 5.46× | 2.62 / 2.28 |
| Mixed | 12 | 83 | 12 | 0.863 | 0.492 | 1.75× | 2.54 / 2.39 |
| Mixed | 16 | 107 | 3 | 3.433 | 0.038 | 91.4× | 4.95 / 2.23 |
| Mixed | 16 | 107 | 6 | 3.947 | 0.047 | 84.2× | 4.95 / 2.23 |
| Mixed | 16 | 107 | 9 | 4.547 | 0.092 | 49.4× | 4.95 / 2.26 |
| Mixed | 16 | 107 | 12 | 5.370 | 0.495 | 10.9× | 4.90 / 2.44 |
| Mixed | 16 | 107 | 15 | 8.342 | 3.312 | 2.52× | 4.46 / 3.15 |
| Mixed | 16 | 107 | 16 | 9.216 | 6.469 | 1.42× | 3.93 / 3.72 |
| Mixed | 20 | 131 | 3 | 47.898 | 0.043 | 1.12e+03× | 36.49 / 2.26 |
| Mixed | 20 | 131 | 6 | 55.279 | 0.053 | 1.04e+03× | 36.49 / 2.26 |
| Mixed | 20 | 131 | 9 | 63.115 | 0.097 | 648× | 36.45 / 2.26 |
| Mixed | 20 | 131 | 12 | 71.399 | 0.505 | 141× | 36.39 / 2.41 |
| Mixed | 20 | 131 | 15 | 81.264 | 3.324 | 24.4× | 35.95 / 3.13 |
| Mixed | 20 | 131 | 16 | 87.317 | 6.494 | 13.4× | 35.45 / 3.70 |
| Local | 16 | 107 | 3 | 0.106 | 0.037 | 2.85× | 2.44 / 2.23 |
| Local | 16 | 107 | 9 | 0.102 | 0.079 | 1.28× | 2.46 / 2.26 |
| Local | 16 | 107 | 15 | 0.102 | 2.298 | 0.0446× | 2.47 / 3.15 |

The shuffled layout gave the same winner in every cell. End-to-end time starts with authoring the common Quantsim circuit, then includes analysis and evolution, 64 amplitude lookups, 256 seeded shots, and releasing the temporary solver state. Process startup and synthetic workload generation are excluded. Stage timings and both layouts are in the [380 fresh-process trials](parity-rank-trials.csv). The run used native Arm macOS, one Rayon worker and the existing decimal 5 GB allocation guard. Timings for the rank sampler use its own global-address ordering.

## What the index compresses

The circuit starts in zero, applies Hadamards on every wire, then a sequence of CX and CCZ gates, and finishes with Hadamards on every wire. A CX permutes basis states. A CCZ changes a sign. The compiler reads backward through the gates to express the three inputs of each CCZ as parities of the wires immediately before final readout. It builds an independent binary basis for those parities. If the basis has rank *r*, the final sign depends on at most *r* bits. A Walsh–Hadamard transform on those bits gives the signed amplitudes on the output row space, and every address outside that space has zero amplitude. Integer coefficients share a denominator of 2ʳ. The rank is an upper bound when phase terms cancel. [Compiler and integer-reference tests](src/bin/parity_rank/kernel.rs)

The benchmark compiler caps the rank at 16 before allocating the exponential table and supports up to 63 wires. The measured widths were 12, 16 and 20. The mixed fixture applies an invertible CX network, 15 CCZs, then the inverse CX network between the Hadamard layers. Changing only the CCZ operands varies the rank at fixed width and gate counts. At rank 3 the same CCZ appears 15 times. The disjoint control keeps CX and CCZ operands inside triples and preserves the gate-type counts. Each case has natural and seeded shuffled wire order. Half of the 64 timed addresses are drawn from the potential support, including zero, and the other half are uniform over all addresses. [Fixture and measurement code](src/bin/parity_rank.rs)

## Correctness and selection

- **Amplitudes.** All 1,212,416 addresses across the 12- and 16-qubit cases were compared with the independent dense complex32 simulator. The maximum absolute complex error was 1.20 × 10⁻⁷ or less. Including 768 additional probes at 20 qubits, the largest difference against production grouped readout was 2.48 × 10⁻¹⁴. The separate six-wire unit test checks every coefficient exactly against an integer sum through the forward circuit.
- **Seeded shots.** All 9,728 automatic shots had nonzero exact probability. With seed 42, the experimental sampler reproduced 2,262 of those shots in their original positions. For all 32 mixed cases, sorting the exact probabilities by the existing grouped factor's local wire order reproduced all 8,192 shots in order. That diagnostic obtained the order from a separate automatic evolution and was excluded from the timing. The six disjoint controls use several factors and consume random numbers separately for each one. [Per-case verification](parity-rank-verification.csv)
- **Selection.** Rank predicts the cost of the transform. The competing cost depends on how large the connected factors become. A production selector needs both estimates, along with a way to preserve the existing seeded stream without paying for grouped evolution first. The implementation lives in the benchmark crate.

## Replay

From the repository root, build the worker and write the measurements to a fresh output directory.

```sh
bench=docs/benchmarks/entropy-budget
cargo test --release --locked --offline --manifest-path "$bench/Cargo.toml" --bin parity_rank --target-dir target
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --bin parity_rank --target-dir target
python3 "$bench/run-parity-rank.py" target/release/parity_rank target/parity-rank-replay
```
