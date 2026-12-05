# Pairwise squared magnitudes in grouped normalization

The [worker scheduling comparison](schedule.md) addresses the four-worker crossover and provides a baseline patch for replay from the subsequent source.

December 5, 2026. The [H₂ worker profile](../chemistry-readout/operator-layout.md#single-worker-stage-timings) attributed 46% of native stack samples to canonical normalization in two distinct 12-wire workloads. After a grouped pair update, the registry semantics require restoring positive zeros and summing squared magnitudes in address order. The [existing rounding check](ordered-mass.md#reusing-the-existing-rounding-check) accelerates the ordered sum if every increment is independent of rounding parity and all partial sums stay within one binary exponent. An inconclusive block is accumulated in its original order.

The new [ARM implementation](../../../crates/quantsim_core/src/core/grouped/mass.rs) keeps the two components of each complex value together. It squares both components, then adds the two squares within each amplitude using a pairwise vector add. Two amplitudes have two independent results. The real square, imaginary square and addition retain their individual binary64 roundings. The addition of positive zero before squaring and writing each component is unchanged. The register arithmetic requires NEON enabled at compile time on AArch64 and uses no raw pointer casts. Other targets keep portable term arithmetic. No additional heap storage is needed.

A successful block already proves the final sum has the starting exponent, so the loop can reuse that exponent for the next block. After any scalar fold it refreshes the exponent from the actual sum. This applies on all platforms. The four independent lanes and the 512-entry minimum are unchanged. ARM with NEON uses blocks of 32 for the canonicalizing fold. Its read-only counterpart, other architectures and the separate large-factor parallel routine keep their previous block sizes. On the targeted path smaller blocks limit the number of terms replayed after an inconclusive check. The size is a measured choice for this CPU.

## Choosing the block size

We captured one in 67 calls with at least 512 entries from the last cc-pVQZ trial at 0.75 Å, and every eligible call from the 12-wire mixed fixture at seed 311. The portable four-lane routine was consistently faster than two, eight or sixteen lanes in the best block configuration for each workload. For the new ARM variant we compared 16, 32, 64, 128 and 256 entries. The 32- and 64-entry blocks had similar time on H₂. The mixed input favored 32. The public benchmarks below include all nine distances and random seeds to check transfer beyond these two inputs.

For the complete repeated call, median milliseconds over four alternating rounds. Each round averages 15 public H₂ calls or 500 grouped mixed evolutions. The portable 64 variant holds the exponent but uses the generic term function. These measurements show the effect of the block size alongside the term implementation. [Tuning samples](pair-mass-tuning.csv)

| Input | Original 128 | Portable 64 | NEON 32 | NEON 64 |
|---|---:|---:|---:|---:|
| Final cc-pVQZ trial | 19.795 | 19.313 | 17.675 | 17.468 |
| Mixed seed 311 | 0.580 | 0.546 | 0.493 | 0.513 |

The [trial capture](../chemistry-readout/capture_trial.py) verifies the complete 0.75 Å trial sequence and final energy before saving the final angle frame. The [repeat runner](profile_mass.rs) recreates the same calls as the tuning harness. Its optional second argument sets the number of repetitions for profiling. Build it with the same command as small_factors.rs, substituting profile_mass.rs. For the NEON 64 variant, change the canonicalizing block size to 64. For the portable 64 variant also replace the terms function body with the portable expression. The baseline patch gives the original 128 variant. Use separate copies for each build.

```sh
python docs/benchmarks/chemistry-readout/capture_trial.py /tmp/h2-trial-workers/worker /tmp/h2-final-angles
/tmp/profile-worker/worker /tmp/h2-final-angles
/tmp/profile-worker/worker mixed
```

## H₂ at nine bond lengths

Both builds use the same reusable Ry/CX layout, one numerical thread per geometry worker and the [reduced PySCF workspace](../chemistry-readout/operator-layout.md). Cells give before / after. Native calls sum public amplitude API time across trials and workers. Ready time starts after workers initialize. Full sweep includes initialization. Timings are means of two runs in opposite orders. Peak is the larger concurrent process RSS sum sampled every 10 ms and can double-count shared pages. Apple M1 Max, release builds. [Raw samples](pair-mass-h2.csv)

| Orbitals | Workers | Native calls (s) | Ready (s) | Full sweep (s) | Peak (MiB) |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 0.122 / 0.104 | 0.464 / 0.450 | 1.358 / 0.949 | 133 / 133 |
| 28 | 5 | 0.135 / 0.116 | 0.133 / 0.131 | 0.561 / 0.560 | 582 / 581 |
| 28 | 9 | 0.147 / 0.127 | 0.100 / 0.097 | 0.603 / 0.599 | 1,021 / 1,018 |
| 60 | 1 | 1.299 / 1.157 | 3.745 / 3.630 | 4.122 / 4.008 | 313 / 316 |
| 60 | 5 | 1.438 / 1.283 | 1.056 / 1.044 | 1.485 / 1.474 | 1,487 / 1,485 |
| 60 | 9 | 1.543 / 1.393 | 0.737 / 0.715 | 1.234 / 1.217 | 2,642 / 2,642 |

The 60-orbital one-worker native calls saved 0.142 s (10.9%), reducing full time by 0.114 s (2.8%). With five and nine geometry workers the native work also fell, with smaller wall-time savings. With 28 orbitals, native calls improved by 13–15%. The single-worker launch times at that basis varied from 0.842 to 1.875 s before and from 0.818 to 1.080 s after. The ready times give a more useful comparison for that row. Peak memory was similar across builds.

## General circuits

Median grouped evolution in milliseconds, before / after. Three seeds and four paired rounds. Measurements exclude circuit construction, export and sampling. Thread counts set the Rayon pool size. Factors below the existing parallel threshold are still evaluated sequentially. The boundary family uses H, Rx, Ry, Rz, CX, CZ and SWAP. The other families exercise registry matrices, three-wire gates and exchange operations. [Fixtures](small_factors.rs) · [Samples](pair-mass-native.csv)

| Family | Wires | 1 worker | 2 workers | 4 workers |
|---|---:|---:|---:|---:|
| boundary | 12 | 0.606 / 0.533 | 0.608 / 0.533 | 0.604 / 0.534 |
| boundary | 15 | 4.195 / 3.882 | 4.186 / 3.884 | 4.167 / 3.885 |
| boundary | 16 | 7.750 / 7.313 | 7.387 / 6.647 | 10.624 / 10.825 |
| boundary | 17 | 14.865 / 13.820 | 13.944 / 12.989 | 17.592 / 15.763 |
| boundary | 18 | 30.083 / 28.189 | 24.582 / 22.576 | 19.826 / 20.098 |
| boundary | 20 | 117.286 / 112.868 | 93.461 / 88.297 | 62.373 / 62.365 |
| matrix | 10 | 0.391 / 0.347 | 0.390 / 0.348 | 0.391 / 0.346 |
| matrix | 12 | 1.212 / 1.102 | 1.203 / 1.095 | 1.206 / 1.102 |
| matrix | 15 | 8.310 / 7.894 | 8.315 / 7.901 | 8.300 / 7.889 |
| matrix | 16 | 14.927 / 14.196 | 11.038 / 10.294 | 12.223 / 11.937 |
| coupled | 4 | 0.038 / 0.038 | 0.037 / 0.037 | 0.037 / 0.037 |
| coupled | 10 | 0.328 / 0.288 | 0.327 / 0.289 | 0.328 / 0.289 |
| coupled | 16 | 11.950 / 11.296 | 9.313 / 8.644 | 11.973 / 11.915 |
| coupled | 18 | 46.409 / 43.510 | 34.632 / 31.949 | 22.513 / 22.206 |
| exchange | 10 | 0.306 / 0.277 | 0.306 / 0.277 | 0.306 / 0.277 |
| exchange | 12 | 0.957 / 0.874 | 0.955 / 0.872 | 0.959 / 0.875 |
| exchange | 16 | 12.326 / 11.629 | 9.468 / 8.702 | 11.718 / 11.990 |
| exchange | 18 | 46.596 / 43.826 | 34.580 / 32.003 | 22.270 / 22.025 |
| exchange | 20 | 180.425 / 174.808 | 127.613 / 120.320 | 69.943 / 69.589 |

The 12-wire boundary improved by 12% on one worker. Large factors also use the read-only ordered sum and separate parallel routines. Only part of their execution is affected. At 20 wires with four workers the boundary timing was effectively unchanged. At 16 wires with four workers both boundary and exchange were slightly slower, and each was faster with two workers. This points to the grain of the parallel work as a separate tuning opportunity.

## Portable control

The portable build uses the original scalar terms and 128-entry blocks, with the exponent held between certified blocks. Node measurements include construction, full export and 256 shots. Median milliseconds across three seeds and four paired rounds after two warmups. [Samples](pair-mass-web.csv)

| Family | 8 wires | 12 wires | 16 wires |
|---|---:|---:|---:|
| boundary | 0.173 / 0.172 | 1.300 / 1.302 | 19.363 / 19.329 |
| matrix | 0.253 / 0.254 | 2.007 / 2.006 | 28.434 / 28.412 |
| coupled | 0.229 / 0.229 | 1.760 / 1.757 | 24.731 / 24.711 |
| exchange | 0.252 / 0.252 | 1.774 / 1.771 | 25.819 / 25.832 |

## Verification and replay

The native control verified SHA-256 over the full exports of 57 circuits at each of one, two and four workers. Each configuration covered 10,073,136 complex amplitudes and 14,592 ordered shots. WebAssembly compared every export byte across 189 prefixes against the previous portable build. All 371,712 complex H₂ amplitudes across 141 trials reproduced the stored digests and all 18 energies matched the saved values exactly, for both builds and each worker count. The engine tests cover the two components of each magnitude, zero signs, subnormals, overflow, ties, exponent transitions and partial final blocks against the scalar fold. The rounding argument assumes round-to-nearest with gradual underflow. Performance on x86 and other ARM processors remains unmeasured.

All 374 native core tests passed. The timing and portable comparisons preceded a lint-only change to the compile-time divisibility assertion. The final source passed the native tests, a WebAssembly build check and formatting. Clippy reported 18 existing warnings outside the changed module. The captured frame reproduced the previously profiled angle bytes.

Apply the [baseline patch](pair-mass-baseline.patch) in a separate copy of the measured checkout. Build small_factors.rs and wasm_factors.rs in each copy using the [native](small-factors.md#replay-mixed-controls) and [portable](matrix-pairs.md) instructions. Build the [molecular workers](../chemistry-readout/trial-sweep.md#verification-and-replay) against each copy. Use the same current Python driver with the default bounded integrals. Run 1, 5 and 9 workers in each build, then reverse both orders.

```sh
b=docs/benchmarks/dense-crossover
python3 "$b/compare_factors.py" /tmp/before/worker /tmp/after/worker
node "$b/compare_factors_web.cjs" /tmp/before.wasm /tmp/after.wasm
```
