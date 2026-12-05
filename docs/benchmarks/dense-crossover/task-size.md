# Sizing normalization tiles inside a fixed native pool

The [group growth comparison](group-growth.md) measures the subsequent change to native allocation during large joins. Apply its baseline patch before replaying earlier comparisons.

December 5, 2026. The [packed real sweep](wide-real.md) found that four workers outperformed eight on some 16–18-wire factors. This comparison keeps the pool fixed and changes the amount of work available to it. It includes real amplitudes and complex gates. The runtime respects the caller's pool, with no additional threads.

## Choosing the tile size

The fused kernel applies each gate and predicts the ordered sum of squared magnitudes over tiles. Wide target strides require a pair of tiles per update. Larger tasks can reduce the number of independent jobs and leave workers waiting. The [earlier minimum grain experiment](small-pools.md#four-versus-eight-workers) found no consistent gain from grouping more tiles. We tried a balanced binary split using Rayon joins, keeping the norm tiles at 1,024 entries and aiming for 2–128 tasks. The minimum span and tile size can limit the actual number of tasks. At 16 wires and eight workers, the 4-task real case took 6.44 ms against 3.88 ms with the original scheduler. The mixed case took 6.66 vs 3.74 ms. We discarded that approach. [Measurements](task-count-pilot.csv) and [diagnostic patch](task-count-probe.patch)

A [second pilot](task-size-pilot.csv) compared fixed tiles of 128, 256, 512, 1,024 and 2,048 entries. At 16 wires and eight workers, the mixed circuit took 3.12 ms with 512 vs 3.98 ms with 1,024. At 18 wires the real circuit took 10.27 vs 9.23 ms, respectively. The smaller tiles also increase the number of summaries to combine. These are medians for seed 311. The task-count pilot used two rounds of eight warm calls per setting. The tile-size pilot used three rounds of six warm calls. The order of tested settings alternated between rounds.

The [retained rule](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs) uses 512 entries per tile for fused updates when there would otherwise be at most 16 full tiles per worker and the pool fits within the system's reported parallelism. Other updates retain the 1,024-entry tiles. The thresholds refer to amplitudes in the current joined factor. On this host a 16-wire group qualifies at four and eight workers, a 17-wire group at eight, and an 18-wire group uses the original tiles at both counts. The existing single-worker and WebAssembly paths are unchanged. Large minimum spans required by matrix operations are respected. Thresholds are measured heuristics. Standalone sums keep their previous tile size.

In the [unguarded comparison](task-capacity-pilot.csv), at 16 wires and 16 workers the mixed case took 8.28 → 10.88 ms with smaller tiles. This machine reports ten logical CPUs. The final policy lazily samples Rust's available_parallelism once per evolution if smaller tiles are considered, defaulting to the original tile size if capacity is unknown or exceeded. The reported capacity is an estimate. Oversubscribed runs use additional software threads on the same physical hardware. These results give no direct evidence for a machine with 16 physical cores. The [capacity diagnostic](task-capacity-probe.patch) restores the unguarded policy.

## Matched grouped evolution

Milliseconds before / after, Apple M1 Max. The baseline uses 1,024 entries for all fused updates. Both builds pack compatible real runs. The [runner](wide_real_runs.rs) starts each input with a connected Ry/CX chain, then applies 150 seeded gates. The [five families](small_factors.rs) cover real H/Ry/CX, mixed rotations and permutations, exchange, controlled matrix powers, and coupled gates including three-wire operations. All final largest groups equal the stated width. The first round checks outputs and is excluded from timings. The remaining three rounds alternate build and pool order. Each process averages three warm calls through 18 wires, one warm call at 20 and one cold call at 22. Medians pool rounds and seeds 53, 197 and 311 at widths 16–18. The 15-, 20- and 22-wire controls use seed 311. The timer covers grouped evolution including selection of tile size, packing and expansion. Peak RSS is the maximum process high-water mark with eight workers across timed rounds, before export or sampling. Retained pages and pool initialization can affect RSS. [Raw timings, peak RSS and digests](task-size.csv)

| Wires | Family | 4 workers (ms) | 8 workers (ms) | Peak MiB, 8 workers |
|---:|---|---:|---:|---:|
| 15 | mixed | 3.37 / 3.37 | 3.37 / 3.37 | 3.2 / 3.2 |
| 15 | real | 3.09 / 3.08 | 3.09 / 3.08 | 3.2 / 3.3 |
| 16 | coupled | 4.29 / 4.20 | 6.67 / 4.97 | 7.0 / 7.0 |
| 16 | exchange | 4.37 / 4.28 | 5.67 / 5.26 | 7.0 / 7.0 |
| 16 | matrix | 5.19 / 5.11 | 7.13 / 5.53 | 7.0 / 7.1 |
| 16 | mixed | 2.69 / 2.76 | 4.49 / 3.62 | 6.9 / 7.0 |
| 16 | real | 2.67 / 2.70 | 4.24 / 3.70 | 6.9 / 7.0 |
| 17 | coupled | 7.84 / 7.78 | 9.66 / 8.54 | 11.0 / 11.0 |
| 17 | exchange | 7.62 / 7.55 | 8.64 / 8.59 | 9.1 / 9.1 |
| 17 | matrix | 9.17 / 9.26 | 10.29 / 9.48 | 9.1 / 11.1 |
| 17 | mixed | 4.54 / 4.51 | 6.93 / 6.12 | 11.0 / 11.0 |
| 17 | real | 4.59 / 4.61 | 5.90 / 5.66 | 9.1 / 9.1 |
| 18 | coupled | 14.50 / 14.77 | 15.07 / 15.04 | 15.1 / 15.1 |
| 18 | exchange | 14.13 / 14.09 | 13.61 / 13.81 | 15.1 / 15.1 |
| 18 | matrix | 17.47 / 17.69 | 16.36 / 16.49 | 15.1 / 15.1 |
| 18 | mixed | 9.24 / 9.36 | 10.86 / 11.25 | 15.1 / 15.1 |
| 18 | real | 8.41 / 8.50 | 9.47 / 9.36 | 15.2 / 15.1 |
| 20 | mixed | 38.31 / 36.89 | 26.05 / 26.36 | 37.2 / 39.2 |
| 20 | real | 33.52 / 33.41 | 27.45 / 27.24 | 37.3 / 35.3 |
| 22 | mixed | 141.97 / 171.61 | 106.02 / 106.24 | 131.5 / 131.3 |
| 22 | real | 128.44 / 129.58 | 91.96 / 92.61 | 131.5 / 131.3 |

All five 16-wire families improve at eight workers, by 7–25%. Four workers remain faster in all five. At 17 wires the improvements at eight workers range from 1% to 12%. At 18 wires, with unchanged tile length, mixed takes 10.86 → 11.25 ms and real takes 9.47 → 9.36 ms. At 16 wires with four workers the result is mixed, including a 2.69 → 2.76 ms increase for the mixed circuit. With the capacity guard and 16 configured workers, the 16-wire mixed case takes 8.52 → 8.75 ms against the baseline in a separate paired comparison. The unguarded pilot had a 31% slowdown in its matched comparison. Oversubscription remains costly. These are separate measurements and the smaller differences vary between runs. Peak memory is similar, with small allocator-dependent changes. Shorter tiles double the number of entries in the metadata cache for affected factors. The amplitude array is unchanged.

The 22-wire four-worker mixed control appears 21% slower in the three cold calls. A [separate repeat](task-size-recheck.csv) on seed 311 alternates the builds for twelve pairs with a fresh process per observation. Cold medians are 136.05 / 135.21 ms and warm medians after one full call are 127.08 / 129.14 ms. Cold times range from 133.90 to 168.85 ms before and 133.61 to 173.91 ms after. The original 21% increase does not reproduce in the longer comparison. The warm median increases by 1.6%. This workload retains the original tile length. The timing data does not identify the cause of the variation.

## Verification and replay

At four and eight workers all 51 fixtures matched the previous build, covering 17,432,576 complex amplitudes and 39,168 ordered shots per build and pool. SHA-256 covers complete little-endian amplitude exports and 256 shots at each of seeds 42, 159 and 1027. The [extended pool comparison](task-size-pools.csv) checks 917,504 amplitudes and 4,608 shots on six circuits at each of 1, 2, 3, 5, 6, 7, 12 and 16 workers, using seed 311 and the same protocol. All 419 native tests passed. A new test changes the factor and pool sizes, reuses stale prefix hints with the same number of tiles, resizes the cache, and checks the ordered norm and every amplitude bit at target strides from 1 to half the group. It includes large minimum spans, signed zeros and subnormal squared terms. Tile sizes affect the hints and the grouping of work. The ordered fold checks the incoming prefix before applying any transfer and replays a tile if the hint fails. The [rounding argument](segment-mass.md#why-the-ordered-result-is-preserved) applies to both lengths.

Clippy retained 18 pre-existing warnings. The WebAssembly library passed its compile check. The changed module is native only. The [three-worker H₂ check](task-size-h2.csv) verifies 371,712 trial amplitudes by digest and 18 energies against the saved reference below the scheduling cutoff. These results cover the local CPU. Different systems may have different optimal tile sizes.

Apply [the reverse patch](task-size-baseline.patch) to a separate source tree for the baseline. Build each version in its own tree using the [worker build instructions](wide-real.md#correctness-and-replay), then run the following. For the task-count pilot, apply the diagnostic patch to the baseline and set TASKS to a power of two or zero for the original kernel. For the tile-size pilot, change the baseline TILE constant. Call the worker with width, family, seed and number of warm calls. Use RAYON_NUM_THREADS to set the pool size.

```sh
bench=docs/benchmarks/dense-crossover
python "$bench/compare_wide_real.py" "$before" "$after" --tiles
python "$bench/compare_wide_real.py" "$before" "$after" --pools
python "$bench/recheck_task_size.py" "$before" "$after"
```
