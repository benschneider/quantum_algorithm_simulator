# Finding independent phase terms after CNOT mixing

On December 3, 2026, six independent CCZ triples remained compressible after a CNOT chain and six rounds of shuffled CNOT pairs connected all 18 wires. The earlier wire-component index reached its rank cap. The parity-coordinate index retained **48 signed coefficients**. For 64 amplitude queries and 256 shots in the existing grouped seed order, end-to-end time fell from **49.87 ms to 1.76 ms**. Redirecting the CZ gates across the triples, at exactly the same gate counts and with the same CNOTs, raised the detected block rank to 18. The prototype declined that input before allocating its transform.

## Method and boundaries

Within a complete Hadamard sandwich on the zero input, trace each diagonal Z, CZ or CCZ operand backward through CX to express its sign in the physical output coordinates. Z contributes an output XOR offset. Repeated identical phase products cancel in pairs. Find independent parity masks by binary elimination, then join coordinates used by the same surviving nonlinear term. Terms in separate blocks depend on independently variable bits. Their Walsh transforms factor exactly, even if their physical masks share wires. An amplitude lookup solves for the requested output coordinates and multiplies the blocks' signed integer coefficients. The stored transform size is the sum of 2 raised to each block's rank. Detection is sufficient and can miss other algebraic simplifications. The benchmark caps each block at rank 16 and addresses at 63 wires. [Compiler and independent forward-sum tests](src/bin/parity_rank/latent.rs)

Sampling adds a separate cost. A block CDF uses the square of each signed coefficient and XORs the sampled block labels into a physical address. This gives the exact distribution with a distinct seeded stream. Two alternatives replay the existing grouped stream. One enumerates the joint support up to 4,096 entries. The other computes the probability mass of each physical output prefix from the block distributions, then resolves the grouped sampler's single random draw bit by bit. It retains only partial XOR values that later blocks can complete. This path accepts a single grouped factor through 22 wires and caps both transitions (65,536) and construction attempts (524,288). On the natural-order scrambled 18-wire fixture it retained 3,619 transitions across all prefixes, with 262,144 possible outputs. [Block sampler](src/bin/parity_rank/latent_draw.rs) · [Physical-order sampler](src/bin/parity_rank/latent_prefix.rs)

## Measured operating range

Natural wire order. Times in ms are medians of five fresh native Arm macOS processes with one Rayon worker. The interval covers authoring a common Quantsim circuit, analysis, 64 amplitude queries, and one batch of 256 shots. All candidate methods decode the actual circuit without fixture metadata. “Block CDF” has its own seeded sequence. “Joint CDF” and “Physical prefixes” were checked against the ordered automatic shots in each reported cell. Full stage timings and peak RSS for both layouts are in the [390 trials](parity-basis-trials.csv).

| Circuit | Wires | Signed coefficient slots | Auto | Previous wire index | Block CDF | Joint CDF | Physical prefixes |
|---|---:|---:|---:|---:|---:|---:|---:|
| visible | 12 | 32 | 0.082 | 0.061 | 0.049 | 0.176 | — |
| hidden | 12 | 32 | 0.346 | 0.308 | 0.050 | 0.173 | 0.234 |
| scrambled | 12 | 32 | 1.195 | 0.464 | 0.054 | 0.279 | 0.491 |
| coupled | 12 | 4096 | 0.543 | 0.329 | 0.172 | 0.300 | 3.221 |
| scrambled-coupled | 12 | 4096 | 1.387 | 0.497 | 0.174 | 0.410 | 3.361 |
| visible | 18 | 48 | 0.103 | 0.082 | 0.061 | — | — |
| hidden | 18 | 48 | 11.596 | — | 0.063 | — | 0.459 |
| scrambled | 18 | 48 | 49.874 | — | 0.067 | — | 1.755 |
| coupled | 18 | rank cap | 21.664 | — | — | — | — |
| scrambled-coupled | 18 | rank cap | 59.725 | — | — | — | — |
| visible | 60 | 160 | — | 0.192 | 0.135 | — | — |
| hidden | 60 | 160 | — | — | 0.133 | — | — |
| scrambled | 60 | 160 | — | — | 0.148 | — | — |
| coupled | 60 | rank cap | — | — | — | — | — |
| scrambled-coupled | 60 | rank cap | — | — | — | — | — |

Visible fixtures keep CNOTs within triples. Hidden fixtures connect the triples with a CNOT chain. Scrambled fixtures add six rounds of shuffled CNOT pairs. In each matched coupled control only the CZ operands change. Both layouts use the same logical circuit with different physical wire labels. Dashes indicate a method outside its budget or comparison range. Automatic comparisons were bounded to 18 wires; there is no 60-wire native timing or seed-equivalence claim. At 60 wires the hidden and scrambled fixtures both retained 160 signed coefficients and had nonzero probability at all 2⁶⁰ addresses. [Circuit and timing harness](src/bin/parity_rank/latent_bench.rs)

## Checks

- The amplitudes matched a separate signed triple-product calculation exactly on **25,344** probes over the independent families. On the 12-wire cases, all **40,960** dense complex32 comparisons passed, with maximum absolute complex error below **6.0 × 10⁻⁸**. Across **41,344** comparisons with automatic execution the maximum was **7.23 × 10⁻¹³** or less. A separate test checks every address on 96 small, seeded circuits with CX and phase gates interleaved.
- The block stream reproduced all **13,824** reference draws on the independent families. The reference uses the analytic 9-to-1 weights and the index's block labeling. The joint and physical-prefix samplers reproduced all **7,680** and **9,216** tested automatic shots respectively. These counts overlap where both methods fit. The compact block stream coincided with automatic in only 216 of 12,288 positions. [Per-case checks and eligibility](parity-basis-verification.csv)
- The previous phase-gate and original-order verification CSVs replayed byte for byte after extracting the shared sign and Walsh routines. The production selector has no dependency on this prototype.

Replay from the repository root with a fresh output directory.

```sh
bench=docs/benchmarks/entropy-budget
cargo test --release --locked --offline --manifest-path "$bench/Cargo.toml" --bin parity_rank --target-dir target
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --bin parity_rank --target-dir target
python3 "$bench/run-parity-basis.py" target/release/parity_rank target/parity-basis-replay
```
