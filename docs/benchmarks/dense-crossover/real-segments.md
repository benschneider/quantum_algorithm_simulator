# Keeping the ordered norm fast beyond 15 wires

The subsequent [mixed circuit comparison](pair-zeros.md) measures a read-only norm for complex outputs of paired matrix rows. Apply its baseline patch before replaying this experiment on the updated source.

December 5, 2026, Apple M1 Max, rustc 1.99.1. The [two-lane sum](real-mass.md) helped real factors up to 15 wires, including the 10- and 12-wire H₂ trials. At 16 wires the native grouped solver uses a different routine for larger factors. With a single worker it sums without changing the stored signs of zeros. With more workers it can update and measure whole tiles in parallel, [predicting two endpoints](segment-mass.md) per tile and [resuming from the true prefix](resume-mass.md) when a prediction fails. The previous change only reached the small-factor routine that restores positive zeros.

## Two changes to the same calculation

The [read-only sum](../../../crates/quantsim_core/src/core/grouped/mass.rs) now shares the existing two-lane check with the smaller real factors on ARM with NEON. It runs from zero in serial evolution and from the actual prefix when resuming a tile. It still leaves the inputs intact, including negative zeros. The existing test for parity independence and exponent range governs acceptance. Otherwise a 32-value block is added in its original order.

In the [threaded predictor](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs) a tile of 512 or 1,024 values is divided into eight consecutive segments. For two possible starting parities the solver computes an ordered sum within each segment. These are independent until the endpoints are composed. The loop now visits 16 bytes of consecutive inputs per segment before advancing to the next pair of segments. This is two real values or one complex value. The step is computed from the element size at compile time. Each segment visits precisely the same addresses in the same increasing order, rounds each square and each addition separately, and supplies the same endpoints to the [existing composition](segment-mass.md#why-the-ordered-result-is-preserved). This also preserves the decision to repair or resume a tile. The change uses safe Rust, constant space and the same task count. The width boundary, solver selection, acceptance checks and other architectures are unchanged.

## Evidence for the access pattern

[Instruction counts](real-segments-instructions.csv) from the release worker on ARM macOS. For each tile size the old real loop processed eight inputs with eight scalar loads, eight scalar multiplies and sixteen scalar additions, taking 35 static instructions including loop control. The new loop processes sixteen inputs with eight 16-byte loads, eight vector multiplies and sixteen vector additions, taking 45 instructions including shuffles and loop control. For sixteen inputs this changes the count from 70 to 45. Both complex loops retain 31 instructions per eight inputs, with some register and load ordering differences. Static counts describe the generated loop on this compiler. Runtime also depends on the rest of the gate and on scheduling.

[Exploratory sweeps](real-segments-pilots.csv) used seed 311 on the real or mixed family, fresh processes and shuffled build and case order. The serial-only change (two) improved the 20-wire real case on one worker from 87.44 to 78.72 ms. At four workers it moved from 34.08 to 33.82 ms. Trying eight interleaved lanes across the whole tile, with scalar fallback (stripe) or a second segmented attempt (hybrid), slowed the two-worker case from 54.82 ms to 58.99 and 58.30 ms. Visiting two or four positions within each pair of segments (step2, step4) gave similar times. A version computing two adjacent squares within a single segment (adjacent) helped real inputs but cost time on mixed inputs. The final loop uses step2 for real values, retaining the original step for complex values. The main comparison below uses the actual production build.

## Runtime and peak RSS

[Default matched sweep](real-segments-wide.csv) on the [seeded controls](wide_real_runs.rs). Real circuits have a connected Ry/CX prefix followed by 150 H/Ry/CX gates on seeded wires. Each cell shows before / after median evolution in ms, including validation, gates, normalization and split checks, excluding full export and sampling. The first round checks outputs. Three timed rounds alternate order and combine seeds 53, 197 and 311 through 18 wires, seed 311 at 20 and 22. A fresh process runs each fixture and worker count. Each observation averages three timed calls after warmup through 18 wires, one after warmup at 20 and one cold call at 22. Peak RSS is the largest process high-water mark from the four-worker timings, measured before export. It can include retained pages from warmup.

| Wires | 1 worker | 2 workers | 4 workers | 8 workers | Peak (MiB) |
|---:|---:|---:|---:|---:|---:|
| 15 | 2.74 / 2.74 | 2.73 / 2.73 | 2.73 / 2.74 | 2.73 / 2.73 | 3.2 / 3.2 |
| 16 | 5.46 / 4.94 | 3.92 / 3.58 | 2.65 / 2.47 | 3.73 / 3.47 | 5.1 / 7.1 |
| 17 | 10.85 / 9.70 | 7.17 / 6.52 | 4.69 / 4.24 | 5.80 / 5.31 | 9.2 / 11.1 |
| 18 | 21.56 / 19.23 | 13.71 / 12.40 | 8.50 / 7.68 | 9.29 / 8.76 | 15.2 / 13.2 |
| 20 | 88.27 / 79.70 | 54.66 / 49.58 | 33.07 / 30.15 | 28.07 / 26.52 | 41.2 / 41.2 |
| 22 | 353.66 / 316.65 | 217.66 / 198.01 | 130.02 / 123.74 | 88.46 / 85.19 | 71.5 / 71.5 |

At 15 wires timing is unchanged. From 16 to 22 the real family has lower medians at every worker count. Four workers give the shortest medians at 16–18 wires, and eight at 20 and 22 on this host. The 16–18-wire peak fluctuates by about 2 MiB in either direction between builds. Peaks at 20 and 22 are nearly identical.

## Three seeds at 20 and 22 wires

The [extended sweep](real-segments-large.csv) uses the same protocol with three seeds at both widths, including full verification on all counts. The 22-wire cold time includes initial worker pool setup. Faster pairs count the comparisons at matched round and seed. Peak is the largest RSS among those nine timed observations per build.

| Wires | Workers | Before (ms) | After (ms) | Change | Faster pairs | Peak (MiB) |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 1 | 88.23 | 79.49 | -9.9% | 9/9 | 38.6 / 38.6 |
| 20 | 2 | 54.34 | 49.19 | -9.5% | 9/9 | 39.0 / 39.0 |
| 20 | 4 | 33.18 | 30.82 | -7.1% | 9/9 | 41.0 / 41.0 |
| 20 | 8 | 27.93 | 26.86 | -3.9% | 8/9 | 41.3 / 41.2 |
| 22 | 1 | 358.42 | 321.90 | -10.2% | 9/9 | 70.6 / 70.5 |
| 22 | 2 | 217.09 | 197.42 | -9.1% | 9/9 | 71.0 / 71.0 |
| 22 | 4 | 129.63 | 124.07 | -4.3% | 9/9 | 71.1 / 71.0 |
| 22 | 8 | 90.98 | 86.51 | -4.9% | 9/9 | 71.5 / 71.5 |

The updated engine was faster in 71 of 72 matched observations. At 22 wires the median reduction was 36.52 ms with one worker and 4.47 ms with eight. The peak at eight workers was 71.5 MiB in both builds. Single-worker gains were near 10% at both widths. The gain was smaller with more workers, while absolute runtime still fell with additional workers. This comparison uses three seeds of one circuit family and one CPU. It does not establish a worker-count rule for arbitrary circuits.

## Control families

Percent change in median time for the other default cases. Negative values denote shorter runs. Phase inserts an Rz partway through, negative inserts an Ry with negative cosine, short interrupts with CZ every sixth gate, relabel substitutes SWAP at those positions, and mixed uses general rotations.

| Wires | Workers | Mixed | Phase | Negative | Short | Relabel |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 1 | +0.0% | -4.0% | -8.9% | +0.0% | -9.8% |
| 16 | 2 | +0.4% | -3.9% | -7.3% | -0.3% | -8.5% |
| 16 | 4 | -5.3% | -1.7% | -4.8% | -3.4% | -8.0% |
| 16 | 8 | -4.3% | -5.4% | -5.3% | -0.0% | -2.0% |
| 20 | 1 | +1.4% | -4.0% | -9.9% | -0.4% | -10.7% |
| 20 | 2 | +1.2% | +1.3% | -7.4% | -0.4% | -9.0% |
| 20 | 4 | -0.5% | -2.3% | -4.6% | -7.2% | -7.7% |
| 20 | 8 | +0.0% | -2.1% | -5.2% | +0.1% | -6.6% |

The solver can resume packing after a negative-cosine rotation when the imaginary components allow it. SWAP can preserve packing through relabeling. The gains persist on both families. The late phase interrupts packing and its gains are smaller. Changes on mixed and short circuits vary by width and worker count.

The [tile controls](real-segments-tiles.csv) add exchange, matrix and coupled fixtures. Changes at the boundary are shown below, pooled across three seeds. In this separate sweep the real medians improved by 7.3–10.3%. The other families varied from −4.5% to +3.6% with no consistent gain. These measurements give limited evidence for small differences.

| Wires | Workers | Real | Mixed | Exchange | Matrix | Coupled |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 4 | -7.4% | +1.9% | +2.5% | -0.2% | -0.8% |
| 16 | 8 | -7.3% | -4.5% | +3.6% | +1.6% | -2.3% |
| 17 | 4 | -8.5% | +0.2% | -1.4% | -0.7% | -0.2% |
| 17 | 8 | -7.6% | -1.2% | -0.8% | +1.5% | +1.2% |
| 18 | 4 | -8.1% | +0.5% | -0.5% | +0.0% | -0.1% |
| 18 | 8 | -10.3% | -0.3% | +2.5% | -1.1% | -0.1% |

## Verification and replay

Each matched fixture checks every complex amplitude byte, including signed zeros, and 256 ordered shots for each of seeds 42, 159 and 1027. Maximum factor size is included in the raw data. The default suite covers 34 fixtures on 1/2/4/8 workers, the tile suite covers 51 on 4/8 workers and the extended suite covers six on 1/2/4/8 workers. After deduplicating by width, family and circuit seed, the 73 fixtures cover 32,964,608 complex amplitudes and 56,064 shots per build. SHA-256 digests match across builds, tested worker counts and overlapping suites. The default suite also matches the previous experiment’s digests. The [WebAssembly comparison](real-segments-web.csv) verified 225 prefixes in Node. The browser UI and non-ARM native performance were outside the check. The [H₂ regression](real-segments-h2.csv) used three geometry workers, matching 371,712 amplitudes by digest and 18 final energies exactly against the [saved reference](../chemistry-readout/trial-reference.csv). The padded trial vectors lie below the changed width range. This is a correctness check only.

All 432 core release tests passed. The new tests check both starting parities with asymmetric increments and half-unit ties at every adjacent pair of positions in both tile sizes, including across segment boundaries. The read-only fold is compared with the serial sum from actual incoming prefixes at exponent boundaries, subnormals, overflow and partial blocks, checking that all input bits are preserved. Clippy retained 18 existing warnings.

Apply the [baseline patch](real-segments-baseline.patch) in a separate copy of the source and build the two workers as in the [wide comparison](wide-real.md#verification-and-replay), using separate Cargo targets. The optional instruction counter uses nm and otool and expects the segment loop layout of the measured compiler. If code generation changes, inspect those loops manually. Use the [existing chemistry environment](../chemistry-readout/workspace-current.md#agreement-and-replay) for the regression and the [portable adapter](matrix-pairs.md) with INCLUDE_PHASE=1 for Node.

```sh
b=docs/benchmarks/dense-crossover
python "$b/compare_wide_real.py" /tmp/before/worker /tmp/after/worker
python "$b/compare_wide_real.py" /tmp/before/worker /tmp/after/worker --tiles
python "$b/compare_wide_real.py" /tmp/before/worker /tmp/after/worker --large-real
python "$b/segment_instructions.py" /tmp/before/worker /tmp/after/worker
cargo test --release --lib --tests --manifest-path crates/quantsim_core/Cargo.toml --locked --offline
```
