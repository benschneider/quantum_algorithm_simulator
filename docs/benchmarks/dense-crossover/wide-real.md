# Threaded updates on packed real amplitudes

The [fixed-pool comparison](task-size.md) measures the subsequent change to normalization tile sizes. Reverse that change first for replay of the earlier benchmarks.

December 5, 2026. The [first packed run](real-runs.md) used the sequential norm on joined factors of 9–15 wires. The [native implementation](../../../crates/quantsim_core/src/core/grouped/real_run.rs) now supports larger factors. The 16-wire boundary selects the normalization routine. Admission still requires eight preceding compatible updates within a factor and a scan proving every imaginary component is positive zero. The size of the participating factor governs this choice, so a wide register with small independent groups can use the smaller routine. No new worker-count or circuit-width cutoff was added.

## Sharing the ordered norm

The [tiled update](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs) operates on either f64 or complex amplitudes. The types provide their squared magnitude, zero check, sequential fold and fallback. For a finite amplitude with imaginary part +0, the rounded real square is the same as the rounded sum of the real and imaginary squares, including underflow to +0. The sequence of terms in each tile is identical. Both representations use the same [tile prediction and validation](segment-mass.md), including exact replay when the predicted exponent fails. The previous gate's tile prefixes can be reused after a representation change because the final check uses the actual incoming sum. The [existing pool policy](small-pools.md) is unchanged. A single worker applies the ordered fold locally. Multiple workers update disjoint regions and compute the tile summaries. Packing and expansion remain sequential, in the original allocation.

The large kernel preserves signed zeros. With imaginary inputs +0 and a nonnegative-sign cosine, Ry produces imaginary components +0 in both outputs for either sign of the sine. A negative-sign cosine can produce −0. The solver checks the registry coefficient before admission or continuation on a large factor. It expands before such a rotation and preserves the pending divisor for the ordinary update. A later run can requalify after a fresh scan. H and CX preserve positive imaginary zeros. Real component signs are kept throughout the tiled norm. Below 16 wires the existing canonicalization of zero signs still applies. An inconclusive split probe expands the state and uses the same division and pivot search as the ordinary solver. SWAP can relabel wires in place.

## Random real gates across the cutoff

Grouped evolution in milliseconds, before / after, on an Apple M1 Max. The baseline packs only 9–15 wires. The [fixtures](wide_real_runs.rs) begin with a Ry/CX chain and then 150 seeded H, Ry and CX gates on arbitrary wires. Largest group size at completion equals the stated width in every case. Each timing includes validation, joins, gates, normalization, checks for splits, and restoration of ordinary layout. Construction, full export and sampling are outside the timer. One process per fixture and pool size. The first round verifies outputs and is excluded from the timings. The remaining three rounds alternate build and worker order. Each process averages three timed calls after a warmup through 18 wires, one after a warmup at 20, and one cold call at 22. Medians combine rounds and seeds, with seeds 53, 197 and 311 through 18 wires and only seed 311 at the larger widths. The 22-wire times include the initial pool setup where applicable. Peak RSS is the largest process high-water mark among the timed runs with four workers, measured before export. It can include retained allocator pages from the warmup. [All timings, sizes, RSS and verification digests](wide-real.csv)

| Wires | 1 worker | 2 workers | 4 workers | 8 workers | Peak MiB, 4 workers |
|---:|---:|---:|---:|---:|---:|
| 15 | 3.05 / 3.03 | 3.06 / 3.05 | 3.06 / 3.04 | 3.05 / 3.04 | 3.3 / 3.2 |
| 16 | 7.34 / 5.46 | 4.89 / 3.91 | 3.27 / 2.74 | 5.47 / 4.29 | 6.7 / 6.8 |
| 17 | 14.38 / 10.86 | 9.00 / 7.20 | 5.85 / 4.60 | 7.94 / 5.86 | 10.8 / 8.9 |
| 18 | 29.86 / 21.82 | 17.72 / 13.77 | 10.76 / 8.43 | 12.40 / 9.38 | 12.9 / 13.0 |
| 20 | 125.94 / 87.06 | 70.49 / 55.06 | 44.77 / 34.05 | 32.44 / 27.27 | 36.9 / 37.0 |
| 22 | 519.90 / 358.88 | 284.12 / 220.63 | 184.51 / 132.15 | 125.11 / 92.39 | 131.0 / 131.1 |

At 22 wires the measured reduction is 31% with one worker and 26% with eight. The result uses the same allocation, with a smaller working set during each compatible gate. Peak RSS at four workers remains around 131 MiB. At 15 wires both versions use the pre-existing packed routine. The timing differences there are small.

A separate [crossover check](wide-real-crossover.csv) uses all three seeds at 18, 19 and 20 wires, comparing four and eight workers. At 19 wires the protocol matches the 20-wire warm timing. The candidate medians at four / eight workers are **8.34 / 9.57 ms** at 18, **16.16 / 16.16 ms** at 19 and **33.57 / 27.29 ms** at 20. This suggests a crossover around 19 wires for these inputs and CPU. The measurements compare separate pool sizes. They do not measure limiting task count inside an eight-worker pool. The existing scheduling policy remains unchanged.

## Transitions and mixed controls

Same units and protocol. Phase replaces one gate with Rz midway through the real tail. Negative replaces one gate with Ry(−4.25) to exercise the signed-zero guard. Relabel uses SWAP every sixth gate. Short uses CZ every sixth gate, leaving little opportunity to meet the eight-update threshold. Mixed uses the [existing random generator](small_factors.rs) with complex gates throughout. The three seeds at 16 wires and one seed at 20 limit the precision of small differences.

| Wires | Family | 1 worker | 2 workers | 4 workers | 8 workers | Peak MiB, 4 workers |
|---:|---|---:|---:|---:|---:|---:|
| 16 | mixed | 6.46 / 6.42 | 4.01 / 4.00 | 2.70 / 2.78 | 4.36 / 4.31 | 6.7 / 6.8 |
| 16 | negative | 7.34 / 5.67 | 4.89 / 4.10 | 3.22 / 2.99 | 5.33 / 4.46 | 6.7 / 6.9 |
| 16 | phase | 7.33 / 6.43 | 4.87 / 4.44 | 3.25 / 3.05 | 5.56 / 5.20 | 6.7 / 6.9 |
| 16 | relabel | 5.98 / 4.54 | 4.01 / 3.18 | 2.64 / 2.28 | 4.41 / 3.41 | 6.7 / 6.8 |
| 16 | short | 6.86 / 6.69 | 4.50 / 4.50 | 3.13 / 3.17 | 5.60 / 5.82 | 6.8 / 6.9 |
| 20 | mixed | 99.29 / 98.92 | 57.43 / 56.80 | 38.69 / 37.75 | 26.43 / 26.13 | 36.9 / 37.0 |
| 20 | negative | 125.86 / 90.58 | 70.78 / 57.50 | 46.31 / 35.60 | 32.41 / 28.89 | 36.9 / 39.0 |
| 20 | phase | 125.82 / 109.00 | 70.89 / 65.69 | 43.97 / 39.88 | 32.61 / 30.17 | 38.9 / 37.0 |
| 20 | relabel | 102.93 / 72.87 | 59.46 / 46.03 | 36.87 / 28.49 | 27.58 / 23.94 | 36.9 / 39.0 |
| 20 | short | 113.70 / 111.00 | 67.29 / 68.08 | 44.11 / 44.64 | 30.70 / 30.85 | 36.9 / 37.0 |

Real prefixes remain useful before a late phase, and SWAP preserves the packed layout. A negative cosine causes expansion, with substantial gains across the complete run. The mixed and short cases have small changes in both directions. At 16 wires the mixed case with four workers takes 2.70 → 2.78 ms and the short case with eight workers takes 5.60 → 5.82 ms. These controls include the generic implementation of the tiled norm and dispatch checks. The result does not establish a gain for arbitrary complex circuits.

## Correctness and replay

Across 34 fixtures, SHA-256 covers all 12,943,360 complex amplitudes and 26,112 ordered shots per build and worker count. All digests match across the builds and counts in the verification round. Each circuit supplies 256 shots at each of seeds 42, 159 and 1027. The crossover check also verifies outputs. All 418 native core tests passed. Added tests compare every component through packing, negative-cosine rotations of either sign and a split, and exercise stale tile hints across a complex-to-real transition, signed zeros, subnormals, multiple strides and pool sizes. Clippy retained 18 earlier warnings. The release WebAssembly modules matched amplitude and shot bytes for 225 prefixes in Node 22.16.0 using the [existing adapter](matrix-pairs.md). The new tiled path is native only. Browser interactions were outside the test.

The [H₂ recheck](wide-real-h2.csv) used the same 28- and 60-orbital stretch at one, three, five and nine geometry workers. All 371,712 complex trial amplitudes by digest and all 18 energies reproduced the saved reference. These are 10- and 12-wire circuits, so the check covers compatibility below the tiled cutoff. The preceding [paired H₂ comparison](real-runs.md#h₂-stretch-with-reusable-angle-buffers) measures the speedup in that range.

Apply [the reverse patch](wide-real-baseline.patch) in a separate copy to recover the preceding build, then build in each source tree with its own target directory. The [comparison script](compare_wide_real.py) requires distinct binaries. Python 3.11 or later supplies the streaming digest. The RSS runner uses getrusage for macOS or Linux.

```sh
bench=docs/benchmarks/dense-crossover
python "$bench/compare_wide_real.py" build /tmp/wide-before
python "$bench/compare_wide_real.py" build /tmp/wide-after
python "$bench/compare_wide_real.py" /tmp/wide-before/worker /tmp/wide-after/worker
python "$bench/compare_wide_real.py" /tmp/wide-before/worker /tmp/wide-after/worker --crossover
```
