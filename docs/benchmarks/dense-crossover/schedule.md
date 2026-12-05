# Keeping grouped evolution in the worker pool

The [segmented normalization comparison](segment-mass.md) rechecks the smaller timing regressions and improves parallel tile prediction. It includes the baseline patch for replay from the next checkpoint.

December 5, 2026. On the [mixed 16-wire circuit](pair-mass.md#general-circuits), the four-worker pool took longer than the two-worker pool. At this size the original solver could send gate updates to workers and then perform a sequential norm reduction. Its combined parallel update and ordered norm started at 18 wires. An external caller also submitted work repeatedly across the circuit.

## Separating two scheduling costs

Exploratory medians for seed 311 with four workers, milliseconds of complete grouped evolution. Each comparison alternated execution from the calling thread and from inside the global Rayon pool using rayon::join. Four measured rounds followed two warmups. The early variant reduced the threshold for both the pair update and standalone norm in a separate build. The final implementation below changes the threshold for pair updates only.

| Wires | Original | Inside pool | Early tiles | Early tiles inside pool |
|---:|---:|---:|---:|---:|
| 16 | 10.773 | 7.057 | 8.291 | 5.062 |
| 17 | 15.727 | 11.752 | 12.946 | 9.109 |
| 18 | 19.825 | 15.918 | 20.376 | 17.285 |

Both changes contributed at 16 and 17 wires. At 18 wires the original already used tiles, so the inside-pool comparison is the relevant one. We tested requiring 1, 4, 8, 16 or 32 tiles per scheduled task across widths 16–18 on two, four and eight workers. Larger grains gave no consistent improvement. The first prototype also increased warm time on a short 16-wire fanout ending at its first eligible gate from 0.170 to 0.206 ms. The final implementation keeps the previous kernel for that case. A separate slowdown on small mixed circuits coincided with the compiler introducing calls to controlled_run inside the pair traversal. Explicit native inlining reduced that overhead. [Pair traversal](../../../crates/quantsim_core/src/core/grouped/dense.rs)

## Dispatch

| Context | Action |
|---|---|
| Independent small factors, even on a wide register | Keep the current caller |
| Native pool with fewer than four workers | Keep the existing pair and reduction policy |
| First pair update on a factor of at least 16 wires with four or more workers | Mark the prefix eligible for handoff |
| Zero or one remaining column | Finish on the current thread |
| At least two columns remain after the eligible column | Run the remaining columns in the current Rayon pool, entering it once if needed |
| Pair update inside the pool, factor of 16 or 17 wires, four or more workers | Update and measure the ordered norm on each 1,024-entry tile |
| Factor of 18 or more wires | Retain the existing tiled kernel threshold and additionally benefit from running the tail inside the pool |
| WebAssembly | Keep sequential execution |

The [handoff](../../../crates/quantsim_core/src/core/grouped/schedule.rs) follows a gate on an actual joined factor. It reuses the state, pending divisor and scratch. There is no connectivity scan, extra state copy or second pool. The [column traversal](../../../crates/quantsim_core/src/core/compact.rs) resumes the same enumerated iterator between complete columns, including on the checked plan route. Validation and authored operation order are preserved. A single remaining column can contain multiple updates, and a large factor can split shortly after the handoff. The rule is a heuristic for amortizing entry cost. The [tile kernel](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs) retains its original certification and ordered fallback. The tile metadata at 16 and 17 wires has 64 or 128 entries, plus repair scratch. It is separate from the caller's grouped amplitude-buffer allowance. Standalone normalization, tensor joins and readout keep the original thresholds.

## Native comparison

Before / after grouped evolution in ms, excluding circuit construction, export and sampling. Medians over three seeds and four alternating rounds, with the pool size fixed per process. Apple M1 Max, macOS arm64, optimized Rust builds. [All samples](schedule-native.csv) · [Fixtures](small_factors.rs)

| Family | Wires | 1 worker | 2 workers | 4 workers | 8 workers |
|---|---:|---:|---:|---:|---:|
| boundary | 12 | 0.532 / 0.547 | 0.536 / 0.542 | 0.538 / 0.539 | 0.535 / 0.534 |
| boundary | 15 | 3.928 / 4.006 | 3.913 / 3.978 | 3.947 / 3.970 | 3.953 / 3.977 |
| boundary | 16 | 7.170 / 7.569 | 6.901 / 6.906 | 10.996 / 5.183 | 15.190 / 9.056 |
| boundary | 17 | 13.819 / 14.096 | 12.928 / 13.123 | 15.716 / 8.992 | 22.055 / 12.652 |
| boundary | 18 | 28.368 / 28.555 | 22.336 / 22.435 | 19.865 / 15.742 | 23.009 / 17.197 |
| boundary | 20 | 115.005 / 115.257 | 91.952 / 88.706 | 62.659 / 54.430 | 49.013 / 45.483 |
| matrix | 10 | 0.348 / 0.347 | 0.351 / 0.346 | 0.347 / 0.351 | 0.346 / 0.346 |
| matrix | 12 | 1.100 / 1.096 | 1.101 / 1.102 | 1.096 / 1.100 | 1.096 / 1.097 |
| matrix | 15 | 7.973 / 8.006 | 7.949 / 8.033 | 8.037 / 8.002 | 8.035 / 7.976 |
| matrix | 16 | 14.447 / 14.439 | 10.446 / 10.488 | 11.933 / 7.682 | 17.692 / 11.099 |
| coupled | 4 | 0.037 / 0.038 | 0.037 / 0.037 | 0.037 / 0.037 | 0.037 / 0.037 |
| coupled | 10 | 0.288 / 0.291 | 0.290 / 0.290 | 0.293 / 0.291 | 0.289 / 0.291 |
| coupled | 16 | 11.362 / 11.329 | 8.565 / 8.633 | 11.963 / 6.816 | 16.980 / 10.430 |
| coupled | 18 | 44.105 / 44.178 | 30.755 / 31.016 | 22.255 / 19.226 | 23.893 / 17.956 |
| exchange | 10 | 0.285 / 0.282 | 0.285 / 0.289 | 0.286 / 0.286 | 0.283 / 0.289 |
| exchange | 12 | 0.880 / 0.896 | 0.901 / 0.913 | 0.898 / 0.906 | 0.891 / 0.910 |
| exchange | 16 | 11.807 / 11.852 | 8.842 / 9.467 | 12.070 / 5.511 | 16.561 / 7.537 |
| exchange | 18 | 44.964 / 44.697 | 31.712 / 31.677 | 21.578 / 17.500 | 24.490 / 17.303 |
| exchange | 20 | 178.818 / 177.740 | 120.043 / 120.257 | 69.238 / 64.132 | 51.599 / 46.772 |

At 16 wires the four-worker pool is now faster than two on all four families. The mixed boundary saves 53% with four workers and 40% with eight. Four workers still outperform eight at 16 and 17 wires, while eight overtake four at 20. These results do not establish a universal crossover. The boundary at 16 wires is 5.6% slower with one worker and exchange at 16 is 7.1% slower with two. Neither takes the new parallel route. The dispatch change affects code generation as well as scheduling, and these measurements do not isolate the cause of the remaining smaller regressions.

## First use, warm use and peak RSS

Four paired rounds, alternating build and worker-count order. The first time measures the initial grouped call in a fresh process after constructing the circuit. It includes any pool initialization triggered by that call. Warm time takes the median of the next ten calls at 16 and 512 wires, or three at 20 wires. The table gives medians over rounds and the largest process RSS across the timing runs from wait4. Output verification is separate. Numeric cases are a GHZ fanout followed by that many CX operations on the final leaf, alternating detach and rejoin. The mixed circuit uses seed 311. The 512-wire case has 256 independent Bell pairs. [Fixture](schedule_prefix.rs) · [Samples](schedule-short.csv)

| Wires | Case | Workers | First (ms) | Warm (ms) | Peak RSS (MiB) |
|---:|---|---:|---:|---:|---:|
| 512 | pairs | 2 | 0.102 / 0.106 | 0.087 / 0.086 | 2.44 / 2.45 |
| 512 | pairs | 4 | 0.101 / 0.103 | 0.085 / 0.085 | 2.45 / 2.45 |
| 512 | pairs | 8 | 0.101 / 0.103 | 0.085 / 0.085 | 2.44 / 2.47 |
| 16 | 0 | 2 | 0.383 / 0.373 | 0.163 / 0.166 | 4.67 / 6.58 |
| 16 | 0 | 4 | 0.408 / 0.396 | 0.179 / 0.187 | 6.69 / 6.64 |
| 16 | 0 | 8 | 0.445 / 0.488 | 0.187 / 0.183 | 6.81 / 6.78 |
| 16 | 1 | 2 | 0.446 / 0.461 | 0.230 / 0.237 | 6.64 / 4.66 |
| 16 | 1 | 4 | 0.532 / 0.472 | 0.309 / 0.280 | 6.67 / 6.64 |
| 16 | 1 | 8 | 0.579 / 0.589 | 0.285 / 0.319 | 6.83 / 6.77 |
| 16 | 16 | 2 | 2.197 / 2.178 | 1.960 / 1.957 | 4.73 / 4.69 |
| 16 | 16 | 4 | 2.210 / 1.695 | 1.943 / 1.459 | 6.27 / 6.75 |
| 16 | 16 | 8 | 2.722 / 2.042 | 2.419 / 1.725 | 6.88 / 6.95 |
| 16 | mixed | 2 | 6.811 / 7.093 | 6.565 / 6.664 | 4.81 / 4.77 |
| 16 | mixed | 4 | 10.864 / 5.105 | 10.474 / 4.771 | 6.83 / 6.84 |
| 16 | mixed | 8 | 14.786 / 9.119 | 14.814 / 8.569 | 6.94 / 7.06 |
| 20 | mixed | 2 | 90.320 / 91.410 | 87.829 / 88.875 | 34.77 / 34.70 |
| 20 | mixed | 4 | 63.370 / 57.343 | 61.836 / 56.615 | 39.00 / 38.89 |
| 20 | mixed | 8 | 50.994 / 47.833 | 49.008 / 45.219 | 37.33 / 37.17 |

The 16-wire mixed case improves on both first and warm calls, with similar peak memory. The disjoint control stays near 0.085 ms warm. A single additional column has small, variable timing differences without handoff. With 16 additional columns the four-worker warm time falls from 1.943 to 1.459 ms. The limit on simultaneously live dense amplitude buffers retains its earlier meaning and excludes scheduling metadata and thread stacks.

## Verification and replay

All 57 native mixed fixtures matched the previous build by SHA-256 over every complex amplitude and every ordered shot, covering 10,073,136 amplitudes and 14,592 seeded shots for each of one, two, four and eight workers. The six short and mixed controls matched by digest for two, four and eight workers. These exported every amplitude at 16 and 20 wires, the first 256 addresses at 512 wires and 128 ordered shots per case. New unit tests compare external and nested execution at the column boundary, including a disjoint operation in the first eligible column, an empty column and a prefix longer than the circuit. They also check the original location of a conflict in that column or a later one and a denied later allocation.

All 376 native core tests passed with four global workers. The [budget recovery](budget-boundary.md) on 12 and 22 wires with two or three detached leaves reproduced the high-budget one-worker reference bytes at the previously problematic limit with four and eight workers. All 189 WebAssembly prefixes matched the previous portable build byte-for-byte. The 16-wire mixed median was 19.650 / 19.610 ms in Node including construction, export and shots. [Portable samples](schedule-web.csv). The [H₂ control](schedule-h2.csv) preserved all 371,712 amplitudes by digest and 18 final energies exactly at one, five and nine geometry workers. Clippy reported 18 existing warnings. Rust formatting and Python lint checks passed. Other host processors remain unmeasured.

Apply the [baseline patch](schedule-baseline.patch) to a separate copy of the measured source. It disconnects schedule.rs and restores the original traversal and thresholds. In each copy build small_factors.rs, schedule_prefix.rs and wasm_factors.rs using the [native](small-factors.md#replay-mixed-controls) and [portable](matrix-pairs.md) instructions. Then run the comparisons below with the respective binaries. The [H₂ driver](../chemistry-readout/trial-sweep.md#verification-and-replay) exercises one numerical thread per geometry at 10 and 12 circuit wires. Its role here is a correctness control.

```sh
b=docs/benchmarks/dense-crossover
python3 "$b/compare_factors.py" /tmp/before/worker /tmp/after/worker --threads 1 2 4 8
python3 "$b/compare_schedule.py" /tmp/short-before/worker /tmp/short-after/worker
node "$b/compare_factors_web.cjs" /tmp/before.wasm /tmp/after.wasm
```
