# Ordered normalization in the grouped solver

The [pairwise squared magnitude comparison](pair-mass.md) measures the subsequent engine change on ARM and provides a baseline patch for replay.

The first experiment below covers small factors. The [boundary sweep](#across-the-native-width-boundary) measures the subsequent extension to all sequential grouped normalization.

The public amplitude call on the final 60-orbital H₂ trial at 0.75 Å spent 249 of 2,221 stack samples in singleton split checks, including 221 in the pivot search. About 396 samples were in finishing normalization, and 653 in the Ry pair update and ordered norm routine, excluding the pair traversal it called. The 12-qubit mixed control with seed 311 spent 234 of 2,237 samples in split checks. Profiles used three seconds of native sampling with a requested 1 ms interval. Grouping the squared magnitudes four or eight at a time while retaining a single running sum left H₂ near 37 ms. The change below reduced the H₂ call from 36.79 to 25.87 ms and the mixed evolution from 0.858 to 0.698 ms (medians of three runs averaging 15 and 500 calls each). [Previous pivot experiment](pivot-search.md)

## Reusing the existing rounding check

The grouped solver normalizes after each gate. Rounding at every addition makes the left-to-right sum of squared magnitudes observable in later amplitudes, split decisions and samples. The native solver for large factors already has a check for when independent accumulators reproduce that sum. The pair updates for small factors now use the same check while restoring the registry's positive zero signs. This also works in WebAssembly. [Shared implementation and tests](../../../crates/quantsim_core/src/core/grouped/mass.rs)

Within one binary exponent, neighboring normal f64 values have uniform spacing. Adding a nonnegative term to a running sum advances it by a whole number of units. Only a half-unit tie can make this increment depend on whether the starting value is even or odd in those units. For each of four lanes, start two trajectories at adjacent values at the bottom of the exponent. If they encounter a tie their distance becomes even and remains even as long as the spacing stays fixed. Adjacent final values within the same exponent thus rule out ties. With nonnegative terms, the sum of the four lane increments bounds every intermediate increment. If the combined increment fits in the actual starting exponent, it reproduces the ordered result bit for bit. Each failed check replays the terms in address order. Zero, subnormal and nonfinite starting sums use the direct loop.

This runs in blocks of 128 amplitudes on factors with at least 512 entries after H, Rx, Ry, Rz or CX. Shorter factors use the original fold. Native factors of 16 wires and above keep their existing normalization paths. The change needs constant extra storage, has linear worst-case time and leaves the split criteria unchanged. The block size and minimum length are heuristics. The proof assumes IEEE 754 binary64 round-to-nearest, ties-to-even. Tests cover ties, exponent transitions, underflow, overflow, signed zeros and partial final blocks.

## Mixed circuits

Native evolution of the complete [mixed fixture](small_factors.rs), excluding construction, export and sampling. Median across three seeds and six alternating repetitions through 16 wires, three repetitions at 18 and 20 wires. Apple M1 Max. The first 63 prefixes cover 933,300 amplitudes and 16,128 seeded shots, with identical binary outputs across builds. The six wide cases add 3,932,160 amplitudes and 1,536 shots, with matching output hashes for one and four threads. [Samples](ordered-mass-mixed.csv) · [Replay protocol](small-factors.md)

| Wires | Threads | Previous (ms) | Shared check (ms) |
|---:|---:|---:|---:|
| 2 | 1 | 0.019 | 0.019 |
| 4 | 1 | 0.023 | 0.024 |
| 8 | 1 | 0.079 | 0.079 |
| 10 | 1 | 0.247 | 0.234 |
| 12 | 1 | 0.880 | 0.706 |
| 15 | 1 | 7.106 | 5.143 |
| 16 | 1 | 12.887 | 12.802 |
| 18 | 1 | 42.599 | 42.580 |
| 20 | 1 | 166.514 | 166.887 |
| 18 | 4 | 20.801 | 21.171 |
| 20 | 4 | 67.874 | 65.426 |

WebAssembly in Node 22.16.0, including construction, export and 256 shots. Four alternating rounds across three seeds after two warmups. Each round averages 50, 8 or 1 executions at 8, 12 and 16 wires respectively. The 63 prefix outputs also matched the previous WebAssembly build byte for byte. [Samples](ordered-mass-wasm.csv)

| Wires | Previous (ms) | Shared check (ms) |
|---:|---:|---:|
| 8 | 0.173 | 0.170 |
| 12 | 1.574 | 1.468 |
| 16 | 24.869 | 22.105 |

## Molecular sweep

Both builds use the [packed angle updates](../chemistry-readout/ordered-tiles.md#packing-uncertain-rows). Nine geometries per basis, two matched sweeps in opposite orders. Native time sums the public amplitude calls across workers. Sweep time includes startup, integrals and solving. Peak RSS is the larger process-tree sum sampled at 10 ms intervals. Each worker configuration reproduced the saved SHA-256 digests for all 371,712 complex amplitudes from 141 trials and all 18 final energies exactly. [Samples and worker loads](ordered-mass-h2.csv) · [Replay](../chemistry-readout/trial-sweep.md#verification-and-replay)

| Orbitals | Workers | Native before / after (s) | Sweep before / after (s) | Peak before / after (MiB) |
|---:|---:|---:|---:|---:|
| 28 | 1 | 0.167 / 0.145 | 0.890 / 1.013 | 137 / 137 |
| 28 | 4 | 0.181 / 0.157 | 0.636 / 0.627 | 494 / 493 |
| 28 | 9 | 0.197 / 0.170 | 0.605 / 0.610 | 1060 / 1056 |
| 60 | 1 | 2.405 / 1.688 | 5.434 / 4.724 | 481 / 482 |
| 60 | 4 | 2.601 / 1.840 | 2.232 / 2.011 | 1855 / 1851 |
| 60 | 9 | 2.753 / 2.004 | 1.464 / 1.359 | 4127 / 4130 |

At 60 orbitals the one-worker native calls saved 0.717 s and the complete sweep saved 0.710 s. At 28 orbitals the native calls saved 22 ms, while startup variation raised mean launch-to-result time by 123 ms. With the worker already loaded, mean sweep time there fell from 0.501 to 0.490 s. Only two matched runs contributed to these means. Peak RSS stayed within 4 MiB across the table. The larger mixed controls show no consistent change after reaching the existing native path at 16 wires.

For a matched build, the small-factor baseline replaces the call to `mass::canonical_sum` in `grouped/dense.rs` with the direct fold in the short-input branch of that function. For wider controls the mixed runner uses widths 18 and 20 at final depth with `RAYON_NUM_THREADS` set to 1 or 4. The recorded mixed baselines used the pivot-search binaries, and the molecular baseline used the packed-row binary. All timings are local to this machine.

## Across the native width boundary

Previously the shared check applied to small pair updates. At 16 wires the native path switched to a direct fold until 18 wires, where it used a per-term check on one or two workers. General matrix updates also retained their previous fold. The same 128-entry block calculation now covers all sequential grouped normalization. It preserves input bits on the ordinary matrix path and at the existing large native pair sizes. Only the small pair path requires restoring positive zeros. A compile-time choice keeps this distinction out of the inner loop. This removes the older per-term implementation. The native parallel path still starts at 2¹⁸ amplitudes with at least four threads. The smaller factors still take the direct fold below 512 entries. No additional buffers or worker threads are needed.

Median complete grouped evolution in milliseconds across seeds 53, 197 and 311 and four alternating repetitions, on the same M1 Max. Pairs show the previous small-factor optimization and the unified implementation. Each build and worker count had a separate verification pass exporting all 4,632,576 complex amplitudes and 4,608 seeded shots across the 18 circuits. The six outputs had the same SHA-256 digest. Timed repetitions exclude construction and export. [Samples](ordered-mass-boundary.csv)

| Wires | 1 thread before / after (ms) | 2 threads before / after (ms) | 4 threads before / after (ms) |
|---:|---:|---:|---:|
| 12 | 0.716 / 0.718 | 0.715 / 0.719 | 0.719 / 0.718 |
| 15 | 5.147 / 5.125 | 5.139 / 5.127 | 5.145 / 5.134 |
| 16 | 12.793 / 8.239 | 13.633 / 7.613 | 16.652 / 11.514 |
| 17 | 25.567 / 15.954 | 24.267 / 14.700 | 27.525 / 18.025 |
| 18 | 42.397 / 31.634 | 36.747 / 25.671 | 21.051 / 20.611 |
| 20 | 166.701 / 123.320 | 141.387 / 99.742 | 64.737 / 65.151 |

The 12- and 15-wire mixed controls already used the shared check. The native improvement at 16 and 17 wires carries through all worker counts. Two threads finish sooner than four at those widths in this fixture. Four threads win at 18 and 20 wires where normalization itself runs in parallel. This crossover depends on factor size and the worker implementation. The table gives no reason to change unrelated dispatch thresholds.

The matrix control starts with the same Ry/CX chain and follows it with 150 seeded XPow, YPow, CXPow and CYPow gates. These use the registry matrix implementation once the chain is joined. One native worker, same seeds and timing protocol. All 310,272 amplitudes and 3,072 shots matched by digest.

| Wires | Matrix control before / after (ms) |
|---:|---:|
| 10 | 0.651 / 0.635 |
| 12 | 2.490 / 2.214 |
| 15 | 19.656 / 16.902 |
| 16 | 38.970 / 32.796 |

The WebAssembly control matched all 63 mixed prefixes and 36 matrix prefixes byte for byte, with full export and 256 seeded shots per prefix in Node 22.16.0. The 28- and 60-orbital molecular sweeps reproduced all 371,712 trial amplitudes by digest and all 18 energies with 1, 4 and 9 geometry workers. Those circuits are below the native width boundary and serve as correctness controls here.

For replay, build the [mixed runner](small-factors.md) and append `boundary` or `matrix` after the binary output filename. Set `RAYON_NUM_THREADS` to the desired count. Compare outputs across builds first. Append `time-only` for repetitions that skip export and leave the binary output untouched. The baseline uses the preceding version of the three files `grouped.rs`, `grouped/mass.rs` and `grouped/ordered_norm.rs` with the same remaining sources, Cargo lock and runner.
