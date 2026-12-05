# Scheduling successive gates on a large factor

The [projected phase query](projected-phase.md) avoids dense expansion for eligible amplitude batches on the Ry-prepared stars.

December 5, 2026. The [phase traversal](phase-runs.md) distributes large grouped phase updates over native workers. The original [grouped scheduler](schedule.md) handed off the remaining circuit after the first eligible pair update. A factor grown entirely by CZ gates could remain on the external thread even with hundreds of parallel phase updates. Every gate then submitted work from outside the pool.

## Rule

After applying a validated operation, the [scheduler](../../../crates/quantsim_core/src/core/grouped/schedule.rs) checks the current widths of the factors containing its operands. Once any reaches 16 wires, the rest of that authored column finishes on the calling thread. If two or more columns remain and multiple workers are available, an external caller submits the remaining evolution to its existing pool once. An existing worker stays in its pool. Single-worker execution stays local. This inspects only touched operands and stops checking once the boundary is reached. Wide registers of small independent factors require no handoff. The criterion uses the actual factor partition after any split. It removes a flag maintained by the pair kernel and applies to all gate families.

The native phase and fused pair kernels now use a shared scheduling predicate. For 16–17 factor wires they use the parallel kernel when already in the pool. For 18 or more they can also use it on the first external operation. Smaller factors retain their existing traversal. The pair kernel keeps its unfused fallback. The phase kernel now runs short external updates at 16–17 wires serially, which can avoid initializing the global pool for a short prefix. The phase traversal uses 1,024 amplitudes per chunk, matching the ordered norm tile size. The standalone norm and tensor-join thresholds are unchanged. Arithmetic, gates, factor splitting, sampling and the WebAssembly path are unchanged.

## Choosing the phase chunk

At 20 wires with two workers, the first prototype increased warm time from 15.03 to 17.48 ms on the H star with 128 added phases. Waiting until a gate reused a previously large factor did not reliably remove this slowdown. Another prototype changed the phase chunk length, retaining the simple handoff after first reaching a large factor. Smaller chunks give the scheduler more regions to distribute when the phase mask excludes some regions entirely.

The exploratory table shows baseline followed by the candidate at each chunk length. Warm median ms for the tilted fixture, three processes with four timed evolutions after a first call. Build order alternated each round. The candidate loaded the chunk length once per process from the environment. Code generation and timings can differ from the production constant. The production implementation uses a fixed length of 1,024, which gave the lowest exploratory time at 20 wires for two, four and eight workers and improved all three over baseline at 16. The release measurements below test this choice independently. [Exploratory samples](phase-tail-grain.csv)

| Wires | Workers | Baseline / 256 / 1,024 / 4,096 / 16,384 / 65,536 |
|---:|---:|---|
| 16 | 2 | 1.521 / 0.933 / 0.896 / 0.885 / 0.854 / 1.372 |
| 16 | 4 | 1.976 / 0.850 / 0.749 / 0.670 / 0.882 / 1.369 |
| 16 | 8 | 4.492 / 1.699 / 1.470 / 1.286 / 2.849 / 1.377 |
| 20 | 2 | 15.118 / 12.820 / 12.436 / 13.895 / 17.287 / 21.232 |
| 20 | 4 | 12.394 / 9.165 / 8.929 / 11.030 / 13.598 / 10.304 |
| 20 | 8 | 12.715 / 8.115 / 7.489 / 8.878 / 11.363 / 16.727 |

## Phase sequences and controls

Start with H on each wire and a CZ star on wire 0. The numeric suffix in a phase label counts additional seeded CZPow operations on arbitrary pairs with varying angles. The tilted case changes the preparation to Ry(0.21 + 0.09j) on wire j before the same star and 128 additional phases. Undo repeats the edges in reverse order with reversed operands. The numeric CX controls, disjoint Bell pairs and mixed cases come from the [same runner](schedule_prefix.rs). Mixed uses seed 311. Each sample starts a fresh process, tests the first call and then repeats evolution ten times at up to 16 wires and three times at 18–20 wires. The disjoint pairs repeat ten times. The table gives before / after median warm times across four alternating rounds in milliseconds. The last two columns are median first time and maximum process peak RSS at four workers. All timings exclude construction and export. Apple M1 Max, release builds. [Raw measurements including one worker](phase-tail-short.csv)

| Wires | Case | Warm, 2 workers | Warm, 4 workers | Warm, 8 workers | First, 4 workers | Peak MiB, 4 workers |
|---:|---|---:|---:|---:|---:|---:|
| 512 | pairs | 0.087 / 0.086 | 0.087 / 0.087 | 0.086 / 0.087 | 0.106 / 0.107 | 2.47 / 2.47 |
| 16 | 0 | 0.160 / 0.158 | 0.170 / 0.172 | 0.171 / 0.170 | 0.380 / 0.382 | 4.67 / 4.67 |
| 16 | 1 | 0.226 / 0.225 | 0.241 / 0.237 | 0.252 / 0.252 | 0.465 / 0.472 | 5.17 / 4.67 |
| 16 | 16 | 1.579 / 1.583 | 1.440 / 1.446 | 1.683 / 1.721 | 1.711 / 1.694 | 6.78 / 6.80 |
| 16 | phase-0 | 0.114 / 0.102 | 0.141 / 0.102 | 0.157 / 0.104 | 0.318 / 0.263 | 6.61 / 4.38 |
| 16 | phase-1 | 0.127 / 0.109 | 0.152 / 0.109 | 0.176 / 0.109 | 0.331 / 0.252 | 4.62 / 4.39 |
| 16 | phase-2 | 0.136 / 0.126 | 0.160 / 0.160 | 0.231 / 0.175 | 0.370 / 0.358 | 4.62 / 6.58 |
| 16 | phase-8 | 0.199 / 0.165 | 0.245 / 0.179 | 0.410 / 0.260 | 0.526 / 0.406 | 4.62 / 4.66 |
| 15 | phase-128 | 0.653 / 0.652 | 0.652 / 0.651 | 0.653 / 0.653 | 0.726 / 0.732 | 3.41 / 3.44 |
| 15 | phase-undo | 0.149 / 0.148 | 0.148 / 0.148 | 0.148 / 0.148 | 0.225 / 0.235 | 3.39 / 3.41 |
| 15 | phase-tilted | 0.652 / 0.652 | 0.652 / 0.653 | 0.653 / 0.652 | 0.729 / 0.728 | 3.42 / 3.44 |
| 16 | phase-128 | 1.522 / 0.878 | 1.981 / 0.739 | 4.507 / 1.333 | 2.226 / 1.363 | 4.70 / 6.64 |
| 16 | phase-undo | 0.302 / 0.296 | 0.325 / 0.306 | 0.375 / 0.338 | 0.525 / 0.521 | 4.69 / 4.69 |
| 16 | phase-tilted | 1.529 / 0.877 | 1.952 / 0.740 | 4.592 / 1.328 | 2.208 / 1.363 | 4.73 / 4.70 |
| 18 | phase-128 | 3.887 / 3.155 | 3.995 / 1.999 | 6.773 / 3.038 | 4.485 / 2.475 | 12.69 / 14.66 |
| 18 | phase-undo | 1.103 / 1.033 | 1.144 / 0.965 | 1.376 / 1.184 | 1.644 / 1.451 | 12.69 / 10.69 |
| 18 | phase-tilted | 3.898 / 3.148 | 4.031 / 2.012 | 6.907 / 2.938 | 4.479 / 2.491 | 12.70 / 10.70 |
| 20 | phase-128 | 15.102 / 14.139 | 12.476 / 12.599 | 13.296 / 8.844 | 14.186 / 11.953 | 36.72 / 36.73 |
| 20 | phase-undo | 4.240 / 4.076 | 3.868 / 3.480 | 4.205 / 3.478 | 5.230 / 4.675 | 36.73 / 34.73 |
| 20 | phase-tilted | 15.034 / 14.090 | 12.406 / 12.017 | 13.527 / 8.597 | 13.743 / 12.196 | 36.73 / 38.67 |
| 16 | mixed | 3.823 / 3.814 | 2.491 / 2.528 | 3.686 / 3.844 | 2.819 / 2.863 | 6.84 / 6.86 |
| 20 | mixed | 56.446 / 56.369 | 38.091 / 38.013 | 26.277 / 25.912 | 39.363 / 40.062 | 36.91 / 36.95 |

For the tilted 16-wire star with 128 extra phases, four workers take 0.740 ms against 1.952 ms before. At 18 wires the corresponding times are 2.012 and 4.031 ms. At 20, the eight-worker run drops from 13.527 to 8.597 ms. With two workers the 20-wire tilted run improves from 15.034 to 14.090 ms, a smaller gain. The 20-wire H star is roughly flat with four workers. The 16-wire H star with zero or one extra phase is faster before any handoff. The 512-wire pair control stays within 1 μs in the reported warm medians. Peak RSS changes in both directions, including an increase from 36.73 to 38.67 MiB for the 20-wire tilted case with four workers. Timing gains depend on width, phase masks and pool size.

## General circuits

Median evolution in ms before / after, three seeds and four rounds with alternating build and worker order. These cases have a prior CX chain and can already trigger the older handoff. They serve as controls. [All samples](phase-tail-tuned.csv)

| Family | Wires | 1 worker | 2 workers | 4 workers | 8 workers |
|---|---:|---:|---:|---:|---:|
| phase | 8 | 0.062 / 0.063 | 0.063 / 0.063 | 0.064 / 0.069 | 0.062 / 0.062 |
| phase | 9 | 0.063 / 0.063 | 0.063 / 0.063 | 0.063 / 0.063 | 0.063 / 0.063 |
| phase | 12 | 0.263 / 0.265 | 0.266 / 0.266 | 0.265 / 0.266 | 0.265 / 0.265 |
| phase | 16 | 3.600 / 3.625 | 2.251 / 2.322 | 1.622 / 1.774 | 2.858 / 3.015 |
| phase | 18 | 13.484 / 13.514 | 7.786 / 7.922 | 4.825 / 4.949 | 6.671 / 7.053 |
| phase | 20 | 59.252 / 59.311 | 38.197 / 37.636 | 27.646 / 27.174 | 19.856 / 20.199 |
| boundary | 12 | 0.492 / 0.497 | 0.497 / 0.497 | 0.498 / 0.499 | 0.498 / 0.502 |
| boundary | 15 | 3.620 / 3.604 | 3.592 / 3.595 | 3.593 / 3.599 | 3.599 / 3.601 |
| boundary | 16 | 6.387 / 6.407 | 3.961 / 3.980 | 2.651 / 2.727 | 4.886 / 4.897 |
| boundary | 17 | 12.303 / 12.316 | 7.063 / 7.123 | 4.544 / 4.592 | 6.952 / 7.000 |
| boundary | 18 | 25.470 / 25.475 | 14.583 / 14.619 | 9.241 / 9.227 | 11.106 / 10.728 |
| boundary | 20 | 102.473 / 102.638 | 56.690 / 57.286 | 38.758 / 39.328 | 26.371 / 27.141 |
| matrix | 10 | 0.352 / 0.352 | 0.350 / 0.351 | 0.355 / 0.351 | 0.351 / 0.350 |
| matrix | 12 | 1.119 / 1.117 | 1.119 / 1.118 | 1.117 / 1.124 | 1.117 / 1.117 |
| matrix | 15 | 8.036 / 8.056 | 8.034 / 8.040 | 8.048 / 8.044 | 8.038 / 8.033 |
| matrix | 16 | 14.447 / 14.464 | 8.303 / 8.313 | 5.137 / 5.264 | 6.829 / 7.001 |
| coupled | 4 | 0.038 / 0.037 | 0.038 / 0.037 | 0.037 / 0.038 | 0.038 / 0.037 |
| coupled | 10 | 0.293 / 0.293 | 0.293 / 0.294 | 0.295 / 0.293 | 0.293 / 0.295 |
| coupled | 16 | 11.427 / 11.467 | 6.896 / 6.930 | 4.458 / 4.464 | 6.933 / 6.642 |
| coupled | 18 | 44.700 / 44.238 | 24.545 / 24.532 | 14.703 / 14.734 | 14.673 / 15.118 |
| exchange | 10 | 0.280 / 0.287 | 0.283 / 0.283 | 0.283 / 0.283 | 0.282 / 0.283 |
| exchange | 12 | 0.885 / 0.902 | 0.892 / 0.891 | 0.890 / 0.890 | 0.890 / 0.891 |
| exchange | 16 | 11.854 / 11.893 | 6.877 / 6.908 | 4.387 / 4.503 | 5.819 / 5.858 |
| exchange | 18 | 44.721 / 44.987 | 24.796 / 24.678 | 14.284 / 14.180 | 13.741 / 13.513 |
| exchange | 20 | 177.481 / 177.550 | 97.818 / 97.832 | 57.900 / 57.695 | 44.850 / 44.239 |

The phase family here mixes phases with rotations and CX. Its 16-wire four-worker median rose from 1.622 to 1.774 ms (9.4%). At 18 wires it rose from 4.825 to 4.949 ms (2.6%) and at 20 it fell from 27.646 to 27.174 ms (1.7%). These cases already had a handoff through CX and therefore gain less from the new scheduler. Changing the phase chunk length can still affect them. The production choice favors the broader range of worker counts on the 20-wire sequences over the fastest 16-wire result.

## Public queries

The timings above use explicit grouped evolution. The [public route check](phase_routes.rs) separately requests 64 evenly spaced amplitudes, including both endpoints, through the automatic API on each of the 16 new sequences. The table compares these values with explicit grouped execution on the same build. The initial compact plan and the method returned by the amplitude batch are separate decisions. A specialized plan may bypass grouped evolution. The comparison between builds for explicit grouped execution below uses full exports. [Routes by fixture](phase-tail-routes.csv)

| Compact plan | Batch method | Sequences | Bitwise equal | Addresses | Max absolute difference |
|---|---|---:|---:|---:|---:|
| Stabilizer | Compact | 5 | 0 | 320 | 6.94e-18 |
| CliffordDiagonal | Compact | 6 | 0 | 384 | 8.36e-18 |
| ProductOrGrouped | Compact | 5 | 320 | 320 | 0.00e+00 |

## Timing the automatic API

Warm median milliseconds before / after for all 64 requested amplitudes, including validation, planning, evolution and lookup. Excludes circuit construction. Each process makes five identical public calls, constructing the state anew each time. We take the median of the last four calls, then the median over four paired processes in alternating build and worker order. Every complex component and the batch method match bitwise across calls, builds and worker counts. We separately execute the compact plan and record the resolved state and grouped storage after the timed calls. [Samples](phase-tail-query.csv) · [Runner](phase_query.rs) · [Driver](compare_phase_query.py)

| Wires | Tail | Resolved state | 2 workers | 4 workers | 8 workers |
|---:|---|---|---:|---:|---:|
| 15 | 128 | Grouped | 3.586 / 3.592 | 3.609 / 3.602 | 3.566 / 3.595 |
| 15 | tilted | Grouped | 3.585 / 3.590 | 3.583 / 3.596 | 3.590 / 3.583 |
| 16 | 128 | CliffordDiagonal | 0.067 / 0.069 | 0.067 / 0.068 | 0.067 / 0.067 |
| 16 | tilted | Grouped | 4.623 / 3.962 | 5.096 / 3.838 | 7.588 / 4.492 |
| 18 | 128 | CliffordDiagonal | 0.069 / 0.071 | 0.068 / 0.071 | 0.071 / 0.071 |
| 18 | tilted | Grouped | 7.014 / 6.245 | 7.144 / 5.114 | 9.779 / 6.115 |
| 20 | 128 | CliffordDiagonal | 0.072 / 0.073 | 0.071 / 0.072 | 0.072 / 0.073 |
| 20 | tilted | Grouped | 19.710 / 18.508 | 17.123 / 17.014 | 17.493 / 13.188 |

The H stars with 128 phases at 16–20 wires resolve to CliffordDiagonal and take around 0.07 ms per batch in both builds. Their advantage comes from the selected representation. All tilted circuits resolve to grouped execution with 2ⁿ stored amplitudes. At four workers, the 16-wire public batch improves from 5.096 to 3.838 ms and the 18-wire batch from 7.144 to 5.114 ms. At 20 wires, eight workers improve from 17.493 to 13.188 ms. This includes planning and readout. At 15 wires the automatic call takes around 3.59 ms, compared with 0.65 ms for explicit grouped evolution. Profiling the setup for a batch of known addresses could explain the difference. The exact match against the previous build is separate from the comparison with explicit grouped execution. The latter can use a different representation from the automatic plan and shows small rounding differences for the H stars.

## Verification and replay

All 384 native core tests passed. The new test grows a 16-wire phase factor in a register with spectators. It checks prefixes around the transition, a disjoint operation in the triggering column, an empty column, external execution, a nested two-worker pool, authored error positions and a memory-budget failure during subsequent growth. The old and new explicit grouped builds agree on full amplitude and seeded shot exports for each new sequence (4,489,216 amplitudes and 2,048 shots across 16 sequences per configuration) and on all 75 general fixtures at one, two, four and eight workers. The general fixtures cover 14,216,496 amplitudes and 19,200 ordered shots per configuration. The [WebAssembly comparison](phase-tail-web.csv) matched 225 prefixes. The [H₂ control](phase-tail-h2.csv) reproduced all 371,712 complex amplitudes by digest and 18 energies at one, three and nine geometry workers. Clippy reported 18 previous warnings. Timings cover one host.

Apply [the baseline patch](phase-tail-baseline.patch) in a separate copy, then use the [scheduling replay](schedule.md#verification-and-replay). Pass `--phase --threads 1 2 4 8` to compare_schedule.py for the extended controls. Pass `--families phase boundary matrix coupled exchange --threads 1 2 4 8` to compare_factors.py, and set `INCLUDE_PHASE=1` for compare_factors_web.cjs. Compile phase_routes.rs in the same way as the other runners and pass `--sequences` with RAYON_NUM_THREADS=4. Build phase_query.rs in both checkouts and pass the two binaries to compare_phase_query.py. The driver defaults for prior comparisons are unchanged.
