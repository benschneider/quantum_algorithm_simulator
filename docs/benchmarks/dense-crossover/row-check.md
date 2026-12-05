# Checking proportional rows during grouped evolution

December 5, 2026. The [wire-local phase query experiment](local-phase.md) observed a roughly 6% slowdown on a four-worker control that builds a 20-wire CZ star and removes its edges in reverse order. This workload evolves the entire grouped state. Its repeated singleton separations require a pivot search, a row comparison and a transfer into a smaller factor. The next search then starts on the remainder.

The [real-row experiment](real-rows.md) extends the check for unequal real inputs. Apply its baseline patch first to reproduce the candidate measured here.

## Growth and undo

The [prefix comparison](row-check-prefix.csv) uses the binaries from the previous experiment and a fresh before/after pair built with the extended fixture driver. Previous and current refer to the two binaries from that experiment. Before has the same solver source as current. After includes the new row checks. Each stage is measured by evolving a fresh circuit. Growth stops after the final leaf joins. The undo estimate subtracts the growth median from the complete circuit median. Four rounds, nine warm calls per process, alternating worker and build orders. Times are milliseconds on Apple M1 Max, release Rust 1.99.1. Subtracting separate medians includes allocation and timing variation.

| Workers | Build | Growth | Complete | Estimated undo |
|---:|---|---:|---:|---:|
| 1 | previous | 1.554 | 4.674 | 3.120 |
| 1 | current | 1.550 | 4.679 | 3.128 |
| 1 | before | 1.551 | 4.680 | 3.128 |
| 1 | after | 1.550 | 3.789 | 2.239 |
| 4 | previous | 1.426 | 3.746 | 2.320 |
| 4 | current | 1.582 | 3.955 | 2.373 |
| 4 | before | 1.574 | 3.977 | 2.403 |
| 4 | after | 1.584 | 3.001 | 1.417 |

An [instrumented build](row-check-instrumentation.patch) records elapsed time inside the phase update. Growth includes gates joining different factors. Undo includes gates acting within one factor. First and retry are the first and subsequent split attempts after a gate. Pivot, compare and transfer nest inside those attempts. The regions overlap, and their independent medians should not be added to obtain a total. The instrumentation changes the binary and its timing. The improved version charges the new remainder check to the first attempt. [Raw samples](row-check-instrumented.csv)

| Workers | Build | Total | Growth | Undo | First | Retry | Pivot | Compare | Transfer |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | prev | 4.699 | 1.547 | 3.129 | 2.377 | 0.393 | 1.149 | 1.205 | 0.414 |
| 1 | current | 4.701 | 1.552 | 3.127 | 2.377 | 0.392 | 1.148 | 1.205 | 0.411 |
| 1 | improved | 3.793 | 1.550 | 2.229 | 1.875 | 0.001 | 0.763 | 0.695 | 0.412 |
| 4 | prev | 3.970 | 1.535 | 2.399 | 1.923 | 0.333 | 0.625 | 1.202 | 0.416 |
| 4 | current | 3.806 | 1.347 | 2.402 | 1.927 | 0.329 | 0.627 | 1.203 | 0.421 |
| 4 | improved | 3.002 | 1.538 | 1.414 | 1.144 | 0.001 | 0.352 | 0.355 | 0.430 |

The previous binaries reproduce a 0.209 ms four-worker difference. About 0.156 ms of that difference already appears in the growth prefix. The instrumented builds reverse the growth difference and have almost identical undo times. The earlier change therefore has no established low-level cause. The new check saves time in the undo itself. Its instrumented four-worker comparison goes from 1.203 to 0.355 ms, and the retry drops from 0.329 to 0.001 ms. The plain before/after growth times are close.

## Changes to the exact check

The [split routine](../../../crates/quantsim_core/src/core/grouped/split.rs) now checks the newly rounded remainder with the existing [minor bound](split-minors.md#why-a-large-minor-rules-out-the-original-split) after a successful singleton separation. If every remaining wire has a witness of nonseparability, the next pivot scan would be fruitless. An inconclusive check retains the original loop and its ability to detach several wires after one operation. The check begins at nine wires. It assumes the same finite binary64 inputs and rounding model as the existing gate-level check.

For the longer comparisons, the first eight columns are checked individually and the remaining columns are processed in groups of eight. The start of each group is aligned in compressed row coordinates. For a run length m equal to the smaller of the wire mask and eight, lane l has offset l + (l AND NOT (m−1)). This inserts the wire bit between runs and handles alternating, short and contiguous runs. The second row starts at the same address with the wire bit flipped. Each lane computes the original rounded complex product and compares both components. The first failing group is replayed in scalar order to recover the original first counterexample. The previous counterexample and sparse occupied-block paths are retained. The pivot tie rule and the criterion for a successful split stay the same. From 2¹⁸ factor entries with at least two native workers the comparison uses ordered parallel searches in tiles of 8,192 columns. WebAssembly is sequential. No extra amplitude buffer is allocated. [Exploratory variants](row-check-pilot.csv) and [low-bit layout test](row-check-unroll.csv) motivated the combined version. Those builds predate the final implementation.

## Full grouped evolution

H preparation and CZ star followed by leaf removal in reverse order (undo), forward order or shuffled order (seed 311). Imaginary adds a quarter-turn phase to the leaves before the star. Unequal uses Ry preparation. Tilted retains the star and applies 128 seeded CZPow gates. [Fixtures](schedule_prefix.rs) and [retained factor sizes](row-check-size.csv). Fresh grouped evolution, excluding construction, export and sampling. Four alternating paired rounds at one, two, four and eight workers. Each warm value is the median of the per-process warm medians. There are ten warm calls for 16 wires and three for 20 and 22 wires. Peak MiB is maximum process RSS for four workers during the timing runs. Comparison uses the local checkout based on d845f84 with the [baseline patch](row-check-baseline.patch) restoring the prior split routine. [First calls, warm medians and peaks](row-check-final.csv)

| Wires | Case | 1 worker ms | 2 workers ms | 4 workers ms | 8 workers ms | Peak MiB |
|---:|---|---:|---:|---:|---:|---:|
| 16 | undo | 0.297 / 0.245 | 0.296 / 0.245 | 0.310 / 0.259 | 0.338 / 0.284 | 4.70 / 4.73 |
| 16 | forward | 0.326 / 0.274 | 0.325 / 0.273 | 0.335 / 0.284 | 0.370 / 0.323 | 4.70 / 4.72 |
| 16 | shuffle | 0.300 / 0.249 | 0.299 / 0.248 | 0.314 / 0.260 | 0.342 / 0.291 | 4.70 / 4.73 |
| 16 | imaginary | 0.298 / 0.246 | 0.296 / 0.246 | 0.310 / 0.260 | 0.342 / 0.285 | 4.72 / 4.73 |
| 16 | unequal | 0.689 / 0.690 | 0.424 / 0.426 | 0.341 / 0.341 | 0.468 / 0.477 | 6.69 / 4.73 |
| 16 | tilted | 1.236 / 1.235 | 0.899 / 0.902 | 0.739 / 0.747 | 1.385 / 1.398 | 4.69 / 4.73 |
| 20 | undo | 4.712 / 3.776 | 4.082 / 3.117 | 3.998 / 2.976 | 3.612 / 2.398 | 38.72 / 38.70 |
| 20 | forward | 5.390 / 4.451 | 4.755 / 3.788 | 4.643 / 3.586 | 4.140 / 3.255 | 38.73 / 36.73 |
| 20 | shuffle | 4.741 / 3.865 | 4.175 / 3.294 | 4.100 / 3.116 | 3.708 / 2.536 | 35.52 / 36.70 |
| 20 | imaginary | 4.621 / 3.773 | 4.090 / 3.131 | 4.073 / 3.027 | 3.614 / 2.369 | 38.75 / 38.75 |
| 20 | unequal | 12.840 / 12.812 | 7.721 / 7.588 | 6.142 / 5.844 | 4.289 / 4.351 | 38.70 / 36.81 |
| 20 | tilted | 22.376 / 22.302 | 12.260 / 12.203 | 9.225 / 9.283 | 7.448 / 7.880 | 34.75 / 34.77 |
| 22 | undo | 18.507 / 15.277 | 17.111 / 13.439 | 16.433 / 12.520 | 13.240 / 8.980 | 134.78 / 134.77 |
| 22 | forward | 20.667 / 17.272 | 19.178 / 15.838 | 17.877 / 13.787 | 15.069 / 11.038 | 134.77 / 134.78 |
| 22 | shuffle | 18.937 / 15.639 | 17.397 / 13.801 | 16.515 / 12.722 | 13.491 / 9.330 | 134.77 / 134.77 |
| 22 | imaginary | 18.769 / 15.277 | 17.142 / 13.468 | 16.338 / 12.593 | 13.200 / 9.028 | 134.77 / 134.73 |
| 22 | unequal | 59.200 / 58.712 | 33.421 / 33.664 | 27.150 / 27.673 | 23.954 / 23.991 | 134.77 / 134.78 |
| 22 | tilted | 116.891 / 117.158 | 64.665 / 64.539 | 46.960 / 57.806 | 39.199 / 39.380 | 132.78 / 132.84 |

All four successful detachment patterns improve at all measured widths and worker counts. Peak memory remains governed by the earlier dense join. At 22 wires the final state retains just 44 amplitudes after successful separation. The unequal Ry case retains all 4,194,304 entries. Its ideal phases cancel, but the exact test does not find a proportional row in the stored floating-point state. This remains a compression opportunity that requires preserving rounding and seeded readout.

The four-worker 22-wire tilted control had two candidate process medians near 68 ms immediately after the eight-worker runs. The other two were near 47 ms. A [fixed four-worker recheck](row-check-fixed.csv) uses six rounds, alternating build order, and 250 ms idle before each new process. Each process performs 12 calls and discards the first three. Median and range of the six process medians in milliseconds. The two protocols differ in both scheduling and warmup.

| 22-wire case | Before | After |
|---|---:|---:|
| phase-tilted | 46.755 (46.480–47.082) | 46.778 (46.530–46.913) |
| phase-undo | 15.475 (15.413–15.554) | 11.123 (11.098–11.249) |

The phase-only slowdown did not persist under the fixed-worker protocol. The 22-wire undo time improved by 28% in this recheck. The original run-order effect remains visible in the raw data and its cause is unresolved.

## Other workloads

The [previous control suite](row-check-schedule.csv) at 20 wires, same protocol, milliseconds before / after. It includes a mixed circuit with seed 311.

| Wires | Case | 1 worker | 4 workers |
|---:|---|---:|---:|
| 20 | 128 | 22.400 / 22.347 | 9.493 / 9.171 |
| 20 | undo | 4.668 / 3.792 | 3.966 / 2.988 |
| 20 | tilted | 22.406 / 22.392 | 9.309 / 9.314 |
| 20 | mixed | 98.764 / 98.586 | 38.263 / 37.210 |

[Position and budget](row-check-position.csv) and [sparse support](row-check-release.csv) controls. Median across 18-wire fixtures within each family and four repeated measurements, milliseconds before / after. The raw results retain the individual fixtures.

| Family | 1 worker | 4 workers |
|---|---:|---:|
| position | 0.968 / 0.934 | 0.761 / 0.728 |
| original | 12.824 / 12.631 | 7.382 / 7.232 |
| spread | 15.181 / 14.969 | 8.579 / 8.519 |
| reverse | 15.944 / 15.094 | 9.190 / 8.237 |

[WebAssembly](row-check-web.csv) runs in Node 22.16.0. Median milliseconds before / after at 16 wires across seeds 53, 197 and 311 and four measured rounds, including construction, export and sampling.

| Family | 16 wires |
|---|---:|
| boundary | 17.691 / 17.657 |
| matrix | 28.414 / 28.379 |
| coupled | 24.722 / 24.678 |
| exchange | 25.808 / 25.789 |
| phase | 10.102 / 10.097 |

## Verification and replay

395 native core tests passed. The new checks inject one-ulp differences at every position of both rows for every wire at width nine, and at tile boundaries with one, two and four workers. They include signed zeros, subnormals and multiple mismatches. The original split and transfer tests remain in force. All full exports and ordered shots in the 18-case sweep matched across builds and worker counts by SHA-256. Each worker count covers 31,850,496 complex amplitudes and 2,304 seeded shots per build. Position, budget, sparse and mixed checks also matched. The portable comparison verified all 225 prefixes byte for byte. The [H₂ sweep](row-check-h2.csv) matched 371,712 amplitudes by digest and all 18 energies at one, three and nine workers. Clippy retained 18 existing warnings. Browser UI interaction was outside the check.

Apply the baseline patch in a separate copy. Build schedule_prefix.rs, release_position.rs, release_wire.rs and wasm_factors.rs as in the [scheduling replay](schedule.md#verification-and-replay). Use compare_schedule.py with both schedule binaries, `--undo --threads 1 2 4 8` and then `--phase --threads 1 4`. Use compare_release.py with `--positions` for the position binaries and without that flag for the wire binaries. Set `INCLUDE_PHASE=1` for compare_factors_web.cjs. Build inspect_detachment.rs in the candidate and run it without arguments. Use [the H₂ driver](../chemistry-readout/layout-loads.md#accuracy-and-replay) for the molecular control.

Pass `label=path` arguments to [profile_split_stages.py](profile_split_stages.py) for the plain prefix comparison. For the instrumented comparison, apply the instrumentation patch after selecting each version, rebuild the schedule binaries and pass `--instrumented`. The timers are for one circuit at a time in an isolated benchmark process. To reproduce the fixed-worker control, use the same schedule binary with arguments `22 phase-tilted 11` or `22 phase-undo 11` and set `RAYON_NUM_THREADS=4` under the protocol above.
