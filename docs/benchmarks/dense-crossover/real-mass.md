# Checking two partial sums together for packed real amplitudes

The subsequent [wide comparison](real-segments.md) measures the read-only sum and the threaded predictor from 16 wires. Apply its baseline patch before replaying this experiment on the updated source.

December 5, 2026, Apple M1 Max. The [layout and worker comparison](../chemistry-readout/workspace-loads.md) found that repeated H₂ trial generation takes a small fraction of the sweep after reusing the Ry/CX layout. We profiled the public amplitude call on the [captured](../chemistry-readout/capture_trial.py) final cc-pVQZ trial at 0.75 Å. It executes an already bound 12-wire circuit from zero and returns all 4,096 complex amplitudes in address order.

## Where the time went

[Stage timings](real-mass-stages.csv) in a separate instrumented build, one worker, medians of the last 90 out of 100 calls. Mapping addresses and selecting a method took 0.474 ms, preparing the amplitude source including evolution took 11.948 ms, and collecting the outputs took 0.172 ms. A three-second macOS stack profile at a requested 1 ms interval recorded 2,193 main-thread samples of the ordinary release worker. The packed real norm accounted for 1,175 top frames (53.6%), the Ry pair traversal for 403 (18.4%) and the CX update for 302 (13.8%). These are sampling estimates. The trial layout, method selection, input and output requests remain unchanged.

## Why two values help

After each gate, normalization uses the sum of squared amplitudes in address order. A different addition order can change the divisor and every subsequent amplitude. The [existing rounding check](ordered-mass.md#reusing-the-existing-rounding-check) partitions a 32-value block among accumulators. In a range of constant floating-point spacing, each lane starts with two adjacent running totals. If the final values are still adjacent and in range, the lane has encountered no parity-dependent rounding tie. If all lanes pass and their combined increment fits in the exponent of the actual running total, the increment reproduces the serial sum. Otherwise the solver replays the block in address order.

The [updated implementation](../../../crates/quantsim_core/src/core/grouped/mass.rs) distributes the same 32 values between two lanes for packed real factors of 9–15 wires on ARM with NEON. It combines both endpoint checks using bitwise OR before branching. A mismatch of exponent bits or adjacency bits sets at least one flag. The sum of increments is used only with zero flags. Each valid increment is at most 52 bits. An increment calculated from invalid endpoints can wrap and is then discarded. The original fit test at the actual incoming total is unchanged. The code uses ordinary Rust with no additional allocation or unsafe operation. The [packed representation](real-runs.md) and [large-factor handling](wide-real.md) keep their previous eligibility rules. Complex values, other architectures and the tiled solver retain four lanes and early rejection. The shared endpoint expression is equivalent to the previous comparisons.

The [tuning runs](real-mass-pilots.csv) use seven shuffled rounds with seed 311, each observation averaging 20 complete public calls. A 64-value block with eight lanes was the fastest candidate with early rejection in an isolated loop on 61 intermediate states. In the public call it took 13.73 ms against 12.61 ms for the original. Two lanes with the original early rejection took 13.03 ms for 32 entries and 12.79 ms for 16, against 12.62 ms in the second pilot. Combining the endpoint checks reduced this to 10.97 ms at 32 entries. The production [public-call comparison](real-mass-profile.csv) took **12.84 → 11.16 ms** (13.1% less time), median of four alternating rounds, each averaging 40 calls. The benefit depends on both the lane count and the way acceptance is checked.

## H₂ across nine bond distances

[Raw observations and worker loads](real-mass-h2.csv) use the same layouts, angle buffers, bounded integrals and geometry queue for each build. Each entry is before / after. Native calls sum public amplitude evaluation times across workers. Ready time starts after worker initialization. Full time includes startup, chemistry, encoding, simulation, hashing and receipt of the last geometry, excluding teardown. Times are medians of five paired runs with alternating build and worker order. Peak is the maximum aggregate RSS across the five runs, sampled at 10 ms. Sampling can miss short peaks and count shared pages more than once.

| Orbitals | Workers | Native calls (s) | Ready (s) | Full (s) | Peak (MiB) |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 0.088 / 0.085 | 0.420 / 0.419 | 0.806 / 0.808 | 133 / 134 |
| 28 | 3 | 0.096 / 0.091 | 0.174 / 0.176 | 0.600 / 0.601 | 358 / 359 |
| 28 | 5 | 0.099 / 0.095 | 0.124 / 0.123 | 0.559 / 0.555 | 587 / 590 |
| 28 | 9 | 0.107 / 0.104 | 0.094 / 0.095 | 0.594 / 0.596 | 1,024 / 1,024 |
| 60 | 1 | 0.849 / 0.743 | 3.334 / 3.205 | 3.712 / 3.591 | 317 / 316 |
| 60 | 3 | 0.911 / 0.800 | 1.374 / 1.336 | 1.799 / 1.764 | 908 / 909 |
| 60 | 5 | 0.954 / 0.834 | 0.970 / 0.940 | 1.397 / 1.371 | 1,487 / 1,489 |
| 60 | 9 | 1.043 / 0.910 | 0.702 / 0.692 | 1.207 / 1.193 | 2,649 / 2,648 |

At 60 orbitals the summed native times fell by 12.1–12.8%, with wins in all five pairs at every worker count. One worker saved 121 ms in the full sweep (3.3%, five paired wins). Three, five and nine saved 35, 26 and 14 ms respectively, each winning four of five pairs. More of the calls overlap at higher concurrency. At 28 orbitals the native gain was 2.8–5.7% with all five paired wins for each worker count, but full times moved by under 1% in either direction. Peak memory stayed within 3 MiB of the previous build for every configuration. Three workers remain a good choice below 1 GiB at 60 orbitals. Five give the shortest full time at 28 orbitals. At 60 orbitals nine save a further 178 ms over five at the cost of 1,159 MiB. Every worker received trials and the three-worker assignments remained within one trial of each other.

The first two rounds showed a slow startup at 28 orbitals and a higher nine-worker full time at 60 orbitals. We retained those observations, ran the wider controls, then extended the comparison by three further matched rounds. All five are included in the table. Full times include work outside the engine, so the native column is the more direct comparison of the change.

## Other circuits

[Grouped evolution](real-mass-controls.csv) in ms, before / after, on the [same seeded families](real_runs.rs). Each row combines three seeds and four alternating rounds. Each observation averages 20 runs through 12 wires and four above, after one warmup. The real family has 150 random H/Ry/CX gates following a connected prefix. Phase inserts one Rz in the middle, relabel uses SWAP every sixth operation, short interrupts with CZ at those intervals and mixed uses general rotations. These times exclude export and sampling.

| Wires | Workers | Real | Phase | Relabel | Short | Mixed |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 0.087 / 0.087 | 0.087 / 0.087 | 0.074 / 0.074 | 0.080 / 0.080 | 0.077 / 0.078 |
| 9 | 1 | 0.088 / 0.089 | 0.097 / 0.097 | 0.075 / 0.076 | 0.097 / 0.097 | 0.095 / 0.096 |
| 12 | 1 | 0.442 / 0.410 | 0.506 / 0.493 | 0.374 / 0.348 | 0.506 / 0.507 | 0.473 / 0.473 |
| 15 | 1 | 3.083 / 2.742 | 3.631 / 3.461 | 2.588 / 2.303 | 3.696 / 3.692 | 3.579 / 3.576 |
| 16 | 1 | 5.489 / 5.502 | 6.435 / 6.454 | 4.535 / 4.550 | 6.760 / 6.781 | 6.423 / 6.450 |
| 8 | 4 | 0.086 / 0.086 | 0.086 / 0.086 | 0.072 / 0.073 | 0.079 / 0.079 | 0.075 / 0.076 |
| 9 | 4 | 0.086 / 0.088 | 0.095 / 0.096 | 0.074 / 0.075 | 0.096 / 0.096 | 0.095 / 0.096 |
| 12 | 4 | 0.441 / 0.412 | 0.507 / 0.493 | 0.374 / 0.347 | 0.506 / 0.507 | 0.474 / 0.474 |
| 15 | 4 | 3.085 / 2.737 | 3.635 / 3.469 | 2.578 / 2.303 | 3.696 / 3.694 | 3.575 / 3.572 |
| 16 | 4 | 2.671 / 2.675 | 2.932 / 2.903 | 2.243 / 2.197 | 2.833 / 2.799 | 2.557 / 2.581 |

Real circuits improved by about 7% at 12 wires and 11% at 15 with one worker. Relabeling retained similar gains, and a late phase retained a smaller gain. Mixed and interrupted circuits changed little. The 9-wire control increased slightly, with no demonstrated gain at this width. No new width threshold was introduced.

The [wide controls](real-mass-wide.csv) run the [previously measured threaded suite](wide-real.md) unchanged. The first round verifies output and the next three alternate order. The table gives medians for the real family, pooling rounds and seeds, in ms. It includes three seeds through 18 wires and seed 311 above that. Each process measures three calls after warmup through 18 wires, one after warmup at 20 wires and one cold call at 22 wires. Peak is the largest process high-water mark across the four-worker timings, measured before export. It can include retained pages from the warmup.

| Wires | 1 worker | 2 workers | 4 workers | 8 workers | Peak (MiB) |
|---:|---:|---:|---:|---:|---:|
| 15 | 3.08 / 2.74 | 3.08 / 2.74 | 3.08 / 2.73 | 3.08 / 2.73 | 3.2 / 3.2 |
| 16 | 5.46 / 5.46 | 3.92 / 3.94 | 2.67 / 2.70 | 3.61 / 3.64 | 7.0 / 7.0 |
| 17 | 10.83 / 10.83 | 7.17 / 7.19 | 4.65 / 4.65 | 5.71 / 5.64 | 11.1 / 9.2 |
| 18 | 21.46 / 21.49 | 13.72 / 13.68 | 8.43 / 8.42 | 9.38 / 9.56 | 15.1 / 15.2 |
| 20 | 88.18 / 88.16 | 55.29 / 54.76 | 33.97 / 34.28 | 28.38 / 28.31 | 41.2 / 41.4 |
| 22 | 353.04 / 353.22 | 217.76 / 218.16 | 130.07 / 129.84 | 88.54 / 88.09 | 71.5 / 71.3 |

The 15-wire real circuit benefits regardless of configured pool size, since its norm runs on one thread. From 16 wires the tiled path uses its own accumulation and the effect is small. Across the mixed, late-phase, negative-cosine, interrupted and relabeled controls at 16 and 20 wires, changes in median time range from −4.3% to +3.6%. Peak RSS fluctuated without a consistent change. The measurements support keeping the optimization within the existing packed sequential path.

## Accuracy and replay

All 371,712 complex amplitudes across 141 H₂ trials matched the [original digests](../chemistry-readout/trial-reference.csv) for each pair of sweeps, including padded addresses and signed zeros. All 18 final energies matched exactly, with maximum differences from the [saved independent full-CI values](../chemistry-readout/workspace-fci.csv) of 2.96 × 10⁻¹² and 2.47 × 10⁻¹² hartree. This changes execution time within the same orbital bases. The 75 small native controls cover 1,547,520 complex amplitudes and 19,200 shots at seed 42 per build and worker count, all byte-identical. The wide controls check 12,943,360 amplitudes and 26,112 shots per build and worker count using seeds 42, 159 and 1027. [Portable checks](real-mass-web.csv) compare WebAssembly output bytes in Node across 225 prefixes. Browser interaction and native x86 performance were outside these tests.

All 430 release core tests passed. The new test checks the packed real sum and every stored component against a scalar fold, with half-ULP ties at each position in two blocks for both starting parities, signed zeros, subnormals, exponent changes, overflow and partial tails. Clippy completed with the existing 18 warnings.

Apply the [baseline patch](real-mass-baseline.patch) to a separate copy of the source tree. Use the [comparison commands](real-runs.md#verification-and-replay) with independent target directories and H2_ROUNDS=5 for the comparison, and the [wide worker driver](compare_wide_real.py) with its default suite. For stage timing, apply the [diagnostic patch](real-mass-stage.patch) on a third copy after the baseline patch and rebuild its profile worker. The following commands assume the chemistry environment and the three sets of binaries from compare_real_runs.py. Stack sampling uses the uninstrumented baseline.

```sh
python docs/benchmarks/chemistry-readout/capture_trial.py /tmp/real-before/h2/worker /tmp/angles
RAYON_NUM_THREADS=1 /tmp/real-stages/profile/worker /tmp/angles 100 2>/tmp/stages.csv
RAYON_NUM_THREADS=1 /tmp/real-before/profile/worker /tmp/angles 500 &
/usr/bin/sample "$!" 3 1 -file /tmp/mass-profile.txt
```
