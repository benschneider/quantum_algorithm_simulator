# Factored parity amplitudes and reusable cumulative probabilities

The December 3, 2026 follow-up to the [mixed sign-gate benchmark](parity-phase.md) separates two costs. The transform can be built once per independent interaction component. Its sampling table can be built on the first nonempty shot request and then reused for every seed on the same state. For the 16-wire disjoint control, 16 batches took 19.82 ms with the previous global index, 0.489 ms after factoring, and 0.333 ms with sampler reuse. Automatic grouped execution took 0.643 ms.

## End-to-end measurements

Natural wire order, medians of five fresh processes per method. Times include authoring the same circuit, preparing its index, looking up 64 amplitudes and drawing 16 batches of 256 shots. Each batch starts from its own seed. The automatic and flat controls also reuse the state or amplitude index across batches. “Rebuild” recreates only the sampler on each batch. “Reuse” prepares it on the first batch. RSS is decimal MB.

| Circuit | Wires | Rank | Auto (ms) | Previous global index (ms) | Factored, rebuild (ms) | Factored, reuse (ms) | Peak RSS, auto / reuse (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Mixed Z/CZ/CCZ | 12 | 6 | 0.662 | 0.306 | 0.330 | 0.123 | 2.70 / 2.31 |
| Mixed Z/CZ/CCZ | 20 | 6 | 55.713 | 0.469 | 0.499 | 0.150 | 36.60 / 2.38 |
| Mixed Z/CZ/CCZ | 20 | 12 | 71.730 | 2.294 | 2.613 | 0.574 | 36.55 / 2.69 |
| Disjoint legacy control | 16 | 15 | 0.642 | 19.822 | 0.489 | 0.333 | 2.57 / 2.41 |
| Independent CCZ triples | 21 | 21 | 0.792 | Rank exceeds 16 | 0.421 | 0.361 | 2.47 / 2.33 |
| Independent CCZ triples | 60 | 60 | 2.187 | Rank exceeds 16 | 1.154 | 0.975 | 2.59 / 2.46 |
| Clifford Z/CZ | 48 | 6 | 0.374 | 0.178 | 0.187 | 0.174 | 2.70 / 2.42 |

On the 20-wire rank-12 mixed circuit, 15 subsequent batches took **2.126 ms** rebuilding the sampling plan and **0.095 ms** reusing it. The first batch, including circuit authoring, amplitude queries and CDF construction, took **0.480 ms** on the reuse path. The measured sampler preparation includes recovering the grouped wire order as well as constructing the cumulative weights. The shuffled circuit gave the same direction of improvement. Timings cover a native Arm macOS release build with one Rayon worker and the existing decimal 5 GB allocation guard. [260 process-level trials](parity-cdf-trials.csv)

## How the two representations fit

A component contains wires linked by authored CX, CZ or CCZ operations. The bounded transform computes signed amplitudes over the parity basis within that component. For a global amplitude, the readout looks up each component's coefficient, multiplies the integer numerators, and applies their common power-of-two normalization. The transform table size scales with the sum of the component tables. This conservative partition can join wires that become separable later. [Factored index](src/bin/parity_rank/factored.rs)

For grouped sampling, computational-basis probabilities are the squares of the signed coefficients. The sampler sums these exact integer weights by local outcome in each final factor, then stores cumulative endpoints and the corresponding physical output bits. Each draw finds the first endpoint strictly greater than its threshold. The plan keeps grouped execution's factor order, including the draws consumed by deterministic spectators. It is tied to the prepared state. Amplitude queries and zero-shot requests leave it unbuilt. Clifford-only circuits instead reuse their affine pivot plan, preserving the stabilizer bit stream. [Prepared readout](src/bin/parity_rank/prepared.rs) · [CDF implementation](src/bin/parity_rank/cdf.rs)

With twenty independent CCZ triples, all 2⁶⁰ global outcomes have nonzero probability, while the amplitude index and sampling plan each store only **20 × 8 = 160 entries**. Quantsim's existing grouped backend also exploits those independent triples. The speed comparison above measures both methods on this workload. Global rank may exceed 16 when each component fits the local rank cap. The current prototype handles up to 63 wires with complete initial and final Hadamard layers and CX/Z/CZ/CCZ between them. For grouped seeded compatibility, the sum of the components' dense dimension bounds must also fit the conservative 2²²-slot budget. This bounds the predictor's agreement with the grouped allocation policy.

## Verification and replay

All **57,344 ordered shots** from the cached plan matched both fresh sampler construction and production automatic execution across 14 fixtures, two wire layouts in the campaign and 16 seeds per fixture. All **139,904** amplitude comparisons against automatic passed, with maximum absolute complex error **2.14 × 10⁻¹⁵**. The independent dense complex32 solver checked every address on the 12- and 16-wire fixtures (139,264 comparisons, maximum error **5.97 × 10⁻⁸** or less). The independent-triple fixtures also matched the analytic product exactly at every probed address, including those at 60 wires. [Verification data](parity-cdf-verification.csv)

From the repository root, use a fresh result directory.

```sh
bench=docs/benchmarks/entropy-budget
cargo test --release --offline --locked --manifest-path "$bench/Cargo.toml" --bin parity_rank --target-dir target
cargo build --release --offline --locked --manifest-path "$bench/Cargo.toml" --bin parity_rank --target-dir target
python3 "$bench/run-parity-cdf.py" target/release/parity_rank target/parity-cdf-replay
```
