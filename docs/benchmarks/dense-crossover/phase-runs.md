# Phase gates on grouped amplitudes

The [subsequent scheduling comparison](phase-tail.md) measures sequences where a phase gate first creates a large factor.

December 5, 2026. The [worker profile](small-pools.md) placed part of mixed-circuit runtime outside the fused pair updates. The controlled phase branch inspected every amplitude and checked every wire for a possible split by searching the whole factor for a pivot. The new [phase update](../../../crates/quantsim_core/src/core/grouped/phase_update.rs) visits the selected addresses in contiguous runs and uses the established two-column test to rule out unnecessary split searches. It handles ZPow, CZ, CZPow, CCZ, CCZPow, CRz and conditional phases produced by X-eigenstate reductions. The existing singleton, fixed-operand, identity, join, memory budget and deferred normalization rules still apply. No new solver or circuit recognizer is needed.

## Address traversal

The original phase operation multiplies address i by the phase exactly when all bits of mask m are set in i. If the lowest required bit has value r, the lower bits are free and each run has length r. The first selected address is m. From a run starting at i, increment by r, then set the required bits with (i+r) OR m. The increment carries across a suffix of ones to the next free zero. Restoring required bits in the cleared suffix gives the smallest selected index after the run. Repeating visits each selected address exactly once. With k active wires the number of complex multiplications remains 2ⁿ⁻ᵏ. The traversal eliminates the test on each of the 2ⁿ addresses and leaves unselected amplitudes untouched. It uses the original complex multiplication, including signed zeros and subnormals.

From 16 factor wires on native pools with at least two workers, the same traversal runs independently on aligned 4,096-element chunks. This matches the chunk size of the existing normalization division. The first selected index in each chunk is its base OR m. A missing high bit moves the index outside the chunk, skipping it. When r exceeds the chunk length, the chunk is wholly selected or wholly skipped. There are no additional amplitude buffers. WebAssembly and smaller factors execute sequentially.

## Separability

The [two-column check and error bound](split-minors.md#why-a-large-minor-rules-out-the-original-split) are shared with matrix updates. For a multi-operand phase on at least nine factor wires, a sufficiently large 2×2 minor for each wire rules out all singleton splits under the existing rounded product test. Phase inputs have already had any pending divisor applied, so the probe uses a divisor of one. If a wire lacks a witness, the original pivot search and exact entry comparisons run on the entire factor. Only that full test can detach a wire. The original arithmetic and factor ordering are preserved. Phase cancellation that genuinely separates a wire still invokes the full test. The number of probes per wire is bounded, and the worst case retains the original scan.

## Native grouped evolution

Median milliseconds before / after. Three seeds and four paired rounds in alternating order on Apple M1 Max, release Rust. The measured interval is grouped evolution, excluding construction, full export and sampling. The new phase family starts with Ry and neighboring CX gates on a chain, followed by 150 seeded gates drawn from ZPow, CZPow, CCZPow, CZ, CCZ, CRz, Ry and CX on variable operands. It shares the prefix, seeds, and parameter generator with the existing families. Matrix, coupled and exchange are controls for unrelated gate paths. The explicit grouped solver measures its own performance. The public automatic planner can choose a different representation. [Fixtures](small_factors.rs) · [Samples](phase-runs-tuned.csv)

| Family | Wires | 1 worker | 2 workers | 4 workers | 8 workers |
|---|---:|---:|---:|---:|---:|
| phase | 8 | 0.075 / 0.062 | 0.074 / 0.061 | 0.076 / 0.061 | 0.075 / 0.062 |
| phase | 9 | 0.105 / 0.062 | 0.105 / 0.063 | 0.106 / 0.062 | 0.106 / 0.063 |
| phase | 12 | 0.542 / 0.261 | 0.548 / 0.262 | 0.549 / 0.262 | 0.550 / 0.263 |
| phase | 16 | 8.963 / 3.590 | 7.356 / 2.267 | 7.770 / 1.625 | 12.800 / 3.190 |
| phase | 18 | 31.970 / 13.488 | 24.491 / 7.757 | 22.225 / 4.810 | 35.810 / 6.968 |
| phase | 20 | 133.061 / 59.202 | 126.519 / 37.679 | 124.315 / 27.216 | 127.389 / 19.934 |
| boundary | 12 | 0.543 / 0.493 | 0.544 / 0.498 | 0.546 / 0.498 | 0.545 / 0.497 |
| boundary | 15 | 3.952 / 3.594 | 3.959 / 3.613 | 3.953 / 3.589 | 3.962 / 3.589 |
| boundary | 16 | 7.243 / 6.445 | 4.788 / 3.962 | 3.808 / 2.683 | 6.457 / 4.571 |
| boundary | 17 | 13.946 / 12.287 | 8.538 / 7.105 | 6.441 / 4.471 | 9.716 / 6.548 |
| boundary | 18 | 28.519 / 25.477 | 17.107 / 14.459 | 11.947 / 9.171 | 16.033 / 11.057 |
| boundary | 20 | 114.681 / 102.601 | 70.148 / 57.328 | 51.130 / 36.173 | 43.521 / 26.124 |
| matrix | 10 | 0.347 / 0.350 | 0.353 / 0.350 | 0.355 / 0.350 | 0.354 / 0.351 |
| matrix | 12 | 1.110 / 1.116 | 1.117 / 1.117 | 1.118 / 1.118 | 1.119 / 1.115 |
| matrix | 15 | 8.031 / 8.033 | 8.026 / 8.056 | 8.042 / 8.024 | 8.030 / 8.039 |
| matrix | 16 | 14.463 / 14.455 | 8.309 / 8.317 | 5.264 / 5.218 | 6.742 / 6.816 |
| coupled | 4 | 0.038 / 0.038 | 0.038 / 0.038 | 0.038 / 0.038 | 0.038 / 0.038 |
| coupled | 10 | 0.294 / 0.291 | 0.292 / 0.294 | 0.296 / 0.293 | 0.295 / 0.294 |
| coupled | 16 | 11.425 / 11.405 | 6.928 / 6.915 | 4.535 / 4.491 | 6.608 / 7.017 |
| coupled | 18 | 44.179 / 44.195 | 24.505 / 24.567 | 14.789 / 14.795 | 15.041 / 15.089 |
| exchange | 10 | 0.281 / 0.282 | 0.283 / 0.284 | 0.285 / 0.282 | 0.286 / 0.284 |
| exchange | 12 | 0.877 / 0.891 | 0.886 / 0.896 | 0.895 / 0.893 | 0.895 / 0.891 |
| exchange | 16 | 11.794 / 11.830 | 6.951 / 6.989 | 4.456 / 4.471 | 5.995 / 5.798 |
| exchange | 18 | 44.679 / 44.762 | 24.656 / 24.875 | 14.221 / 14.421 | 13.758 / 13.494 |
| exchange | 20 | 177.171 / 178.507 | 97.765 / 98.082 | 57.581 / 57.486 | 44.547 / 43.463 |

At 20 wires with eight workers, grouped evolution improves 6.39× on the phase family and 1.67× on the mixed boundary family. Four workers remain the faster setting at 16 and 18 wires in the phase family. The other families mostly track the baseline. The eight-worker coupled control at 16 wires was 6.2% slower in this comparison and uses a different gate mix.

A [public route check](phase-runs-routes.csv) selected the grouped compact plan on all 18 phase fixtures. The public batch method was Compact on 64 evenly spaced addresses including the first and last. All 1,152 complex amplitudes matched explicit grouped execution bit for bit. This checks routing and output for these requests. The native timing table excludes public planning and readout. Build [phase_routes.rs](phase_routes.rs) like the other native runners and run with four workers to reproduce.

## Separating the changes and measuring memory

Warm grouped evolution in ms. Columns add one change at a time. The final column gives baseline / final maximum process peak RSS in MiB. One process per width, family, worker count and build in each of two rounds with opposite build and worker order. Each process runs three seeds with one warmup and two measured calls per seed. Each timing cell is the median of 12 measurements. Peak covers the process lifetime without full export. The intermediate builds keep the phase functions in the parent module. Small differences can reflect code generation and measurement variation. [Staged measurements](phase-runs-stages.csv) · [Runner](compare_phase_runs.py)

| Family | Wires | Workers | Baseline | With split probe | With selected runs | With workers | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|
| phase | 12 | 4 | 0.655 | 0.457 | 0.264 | 0.260 | 2.58 / 2.58 |
| phase | 16 | 4 | 7.550 | 5.496 | 2.808 | 1.541 | 6.84 / 6.88 |
| phase | 18 | 4 | 22.048 | 18.023 | 7.855 | 4.858 | 12.98 / 12.97 |
| phase | 20 | 1 | 132.530 | 99.150 | 59.981 | 60.012 | 34.77 / 34.70 |
| phase | 20 | 4 | 128.114 | 84.435 | 50.293 | 26.300 | 39.02 / 39.06 |
| phase | 20 | 8 | 128.048 | 92.503 | 53.436 | 19.414 | 39.30 / 37.31 |
| boundary | 12 | 4 | 0.613 | 0.533 | 0.485 | 0.473 | 2.58 / 2.58 |
| boundary | 16 | 4 | 3.623 | 3.473 | 3.174 | 2.656 | 6.88 / 6.89 |
| boundary | 18 | 4 | 11.724 | 11.444 | 9.881 | 9.089 | 13.00 / 12.95 |
| boundary | 20 | 1 | 122.977 | 114.844 | 103.070 | 104.662 | 38.70 / 34.69 |
| boundary | 20 | 4 | 51.044 | 47.908 | 40.609 | 38.403 | 39.00 / 37.12 |
| boundary | 20 | 8 | 43.243 | 39.159 | 32.391 | 26.582 | 37.23 / 39.25 |

In the 20-wire phase case at eight workers, each step reduces warm runtime by more than 30 ms. The gains transfer to the mixed case, where fewer gates use the phase branch. Memory has no consistent change. At 20 wires with eight workers the peak drops about 2 MiB in the phase case and rises about 2 MiB in the mixed case. The two processes per configuration limit precision.

## Portable execution

Median ms before / after, including circuit construction, execution, full amplitude export and 256 seeded shots. Single-threaded WebAssembly in Node. [Timings](phase-runs-web.csv)

| Family | 8 wires | 12 wires | 16 wires |
|---|---:|---:|---:|
| boundary | 0.180 / 0.176 | 1.315 / 1.195 | 19.391 / 17.575 |
| matrix | 0.255 / 0.257 | 2.025 / 2.022 | 28.408 / 28.404 |
| coupled | 0.230 / 0.229 | 1.787 / 1.789 | 25.000 / 25.087 |
| exchange | 0.257 / 0.257 | 1.776 / 1.772 | 25.802 / 25.803 |
| phase | 0.174 / 0.155 | 1.377 / 0.689 | 21.082 / 10.156 |

## Checks and replay

All 383 native core tests passed. The new tests compare every nonzero eight-bit mask against the original loop and test larger masks that straddle chunks or select full chunks. Inputs include signed zeros and subnormals. A CZ star loses exactly the intended leaf after the inverse edge at 8, 9, 10 and 16 wires, covering the split-probe and worker boundaries. The native export comparison checked 14,216,496 complex amplitudes and 19,200 ordered shots across 75 fixtures at each worker count against the baseline. The portable comparison matched 225 prefixes, including 36 phase prefixes. The [H₂ control](phase-runs-h2.csv) matched 371,712 trial amplitudes by digest and 18 final energies at one, three and nine geometry workers. Clippy retained 18 prior warnings. We tested one native processor and a Node WebAssembly build. The browser application was not deployed.

Apply [the baseline patch](phase-runs-baseline.patch) in a separate copy. Follow the [scheduling replay](schedule.md#verification-and-replay) using `--families phase boundary matrix coupled exchange --threads 1 2 4 8` for compare_factors.py and `INCLUDE_PHASE=1` for compare_factors_web.cjs. The previous driver defaults remain available. For the intermediate builds, apply [the probe patch](phase-runs-probe.patch) to the baseline and then [the traversal patch](phase-runs-serial.patch) to that probe build. Compile repeat_factors.rs as described in [the segmented predictor experiment](segment-mass.md#verification-and-replay) for all four sources. Pass the four binary paths in order to compare_phase_runs.py.
