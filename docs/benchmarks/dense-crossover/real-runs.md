# Contiguous real amplitudes during grouped evolution

The [threaded comparison](wide-real.md) extends packed real updates across the 16-wire boundary and measures their worker crossover. Reverse that change first when replaying the earlier experiments.

December 5, 2026. The [trial-generation comparison](../chemistry-readout/workspace-sweep.md) identified public amplitude evaluation as the largest single stage of the 60-orbital H₂ sweep. We [captured](../chemistry-readout/capture_trial.py) the last trial at 0.75 Å after verifying its full sequence. A three-second native profile of repeated public calls gave 2,198 stack samples. Computing the ordered norm accounted for 903 top frames (41%), and two pair-update routines accounted for 580 and 478 (48% combined). At the 4,096-entry layer, 2,047 Ry updates target local bit 11, with 1,799 consuming a pending divisor. The most frequent CX uses control bit 10 and the same target. These updates visit long contiguous spans.

A pilot that kept the complex layout and computed only the real part took 17.53–18.11 ms, with the original at 17.57–17.69 ms. We discarded it. The [retained implementation](../../../crates/quantsim_core/src/core/grouped/real_run.rs) packs the real components into the first half of the existing allocation. The captured call takes **17.60 → 12.55 ms**, a 29% reduction. Each [sample](real-runs-profile.csv) averages 40 complete calls, with four alternating rounds and one numerical worker. Timing excludes trial generation and includes planning, evolution and all 4,096 outputs.

## Conditions and transitions

The native grouped solver watches consecutive H, Ry and CX updates within a single joined factor of 9–15 wires. After eight compatible updates it checks the current state on the next update. Every imaginary component must have the exact bits of +0. It remembers a failed scan for the rest of that run. A successful scan allows forward compaction in place. Each real amplitude then occupies one f64 for the duration of the run. Capacity and memory accounting stay the same. This reduces the working set for the updates, with no additional state allocation. The threshold is a conservative heuristic for amortizing conversion. The width range follows the existing split-probe and large-factor scheduling thresholds. The gate sequence and actual amplitudes determine eligibility independently of the application.

The [gate formulas](../../../crates/quantsim_core/src/core/grouped/dense.rs) are shared for real and complex values. Each uses the registry coefficients and divides by the pending norm at the same point. With real input the omitted imaginary outputs are signed zeros, which the ordinary norm pass restores to +0. Squaring the real component gives the same magnitude squared as adding a zero imaginary square. The [ordered sum](../../../crates/quantsim_core/src/core/grouped/mass.rs) retains its rounding check and scalar replay. The [split probe](../../../crates/quantsim_core/src/core/grouped/split.rs) reads the same normalized values as complex numbers on demand. If a split remains possible, the run expands in reverse index order, materializes the divisor and runs the full split test. An incompatible gate, a change of factor, a join, or completion of the requested prefix restores the complex layout. SWAP only changes wire labels and can preserve a run. The seeded sampler receives the ordinary final state.

## H₂ stretch with reusable angle buffers

Seconds, before / after. Two paired rounds in opposite orders, means for time and maximum sampled process-tree RSS across the runs. Each sweep includes all nine distances. The native column sums public call times across geometry workers. Ready time starts after all workers initialize. Full time includes startup and chemistry through receipt of the last geometry. RSS is sampled every 10 ms, which can miss brief peaks and count shared pages repeatedly. Both builds use the same workers and angle buffers. [Runs and CPU loads](real-runs-h2.csv)

| Orbitals | Workers | Native calls (s) | Ready (s) | Full (s) | Peak MiB |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 0.105 / 0.087 | 0.441 / 0.429 | 0.839 / 0.940 | 133 / 133 |
| 28 | 3 | 0.114 / 0.096 | 0.182 / 0.173 | 0.612 / 0.597 | 368 / 358 |
| 28 | 5 | 0.116 / 0.097 | 0.128 / 0.123 | 0.561 / 0.551 | 588 / 583 |
| 28 | 9 | 0.125 / 0.107 | 0.093 / 0.089 | 0.601 / 0.614 | 1,026 / 1,025 |
| 60 | 1 | 1.162 / 0.834 | 3.611 / 3.284 | 3.989 / 3.663 | 313 / 317 |
| 60 | 3 | 1.258 / 0.905 | 1.435 / 1.346 | 1.861 / 1.771 | 905 / 906 |
| 60 | 5 | 1.270 / 0.944 | 1.034 / 0.959 | 1.464 / 1.388 | 1,484 / 1,487 |
| 60 | 9 | 1.399 / 1.022 | 0.734 / 0.744 | 1.244 / 1.247 | 2,641 / 2,643 |

At 60 orbitals, one worker saves 328 ms in the engine and 326 ms over the full stretch. With three and five workers the measured full savings are 90 and 76 ms. At nine workers, the full time changes by +3 ms despite a reduction of 377 ms in summed native calls. The calls overlap, and the full sweep includes integral preparation and startup. At 28 orbitals, one worker saves 18 ms of native execution, while launch-to-result time increases by 101 ms. The two candidate full times were 1.081 and 0.799 s. These short runs have substantial startup variation. Memory usage at fixed worker count remains similar. Every run matched the [ordered trial amplitude digests and energies](../chemistry-readout/trial-reference.csv) for 371,712 amplitudes and 18 final energies across both bases. The [separate full-CI comparison](../chemistry-readout/workspace-fci.csv) quantifies agreement within each orbital basis.

## Transfer to random circuits

Each [fixture](real_runs.rs) begins with a connected Ry/CX chain, followed by 150 seeded operations on arbitrary wires. Real uses H, Ry and CX. Phase replaces operation 76 of the tail with Rz. Relabel replaces every sixth tail operation with SWAP. Short uses CZ at those intervals. Mixed uses the [earlier random gate generator](small_factors.rs). Each cell shows milliseconds for grouped evolution, before / after, median across three seeds and four alternating rounds. Each observation averages 20 calls through 12 wires and four at larger widths after one warmup. Export and sampling are checked separately. Configured threads refer to the native pool. The packed updates here run sequentially. [Raw samples](real-runs.csv)

| Wires | Threads | Real | Phase | Relabel | Short | Mixed |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 0.086 / 0.088 | 0.085 / 0.088 | 0.072 / 0.074 | 0.078 / 0.081 | 0.075 / 0.077 |
| 9 | 1 | 0.102 / 0.087 | 0.102 / 0.097 | 0.087 / 0.074 | 0.095 / 0.099 | 0.093 / 0.095 |
| 12 | 1 | 0.549 / 0.436 | 0.548 / 0.508 | 0.466 / 0.371 | 0.495 / 0.510 | 0.466 / 0.469 |
| 15 | 1 | 4.006 / 3.044 | 4.003 / 3.668 | 3.342 / 2.533 | 3.624 / 3.727 | 3.518 / 3.533 |
| 16 | 1 | 6.991 / 7.195 | 6.978 / 7.185 | 5.793 / 5.881 | 6.678 / 6.862 | 6.308 / 6.510 |
| 8 | 4 | 0.085 / 0.087 | 0.085 / 0.088 | 0.071 / 0.073 | 0.078 / 0.081 | 0.074 / 0.076 |
| 9 | 4 | 0.102 / 0.087 | 0.102 / 0.096 | 0.087 / 0.074 | 0.095 / 0.096 | 0.093 / 0.094 |
| 12 | 4 | 0.549 / 0.440 | 0.549 / 0.513 | 0.466 / 0.371 | 0.496 / 0.509 | 0.465 / 0.472 |
| 15 | 4 | 4.009 / 3.042 | 4.009 / 3.645 | 3.343 / 2.535 | 3.633 / 3.729 | 3.528 / 3.524 |
| 16 | 4 | 3.145 / 3.196 | 3.172 / 3.178 | 2.580 / 2.647 | 3.022 / 3.074 | 2.620 / 2.610 |

At 12 and 15 wires real circuits improve by 21% and 24% with one worker. The benefit survives relabeling and partly survives a late phase. The interrupted and mixed controls show little benefit. Some fixtures, including 8- and 16-wire controls outside the range, take about 3% longer. The comparison includes changes to dispatch and generated code for the shared generic arithmetic. Their individual contributions remain unresolved. Expanding the range would require measuring the crossover with the existing threaded normalization.

## Verification and replay

All 75 fixtures match across builds and pool sizes, including 1,547,520 complex amplitudes and 19,200 ordered shots at seed 42 per batch. The comparison verifies complete serialized bytes. The driver requires distinct binaries. All 416 native core tests pass, including per-gate comparisons of factor order, wire labels, pending divisors and amplitude bits through joins, relabeling, splits and a late complex phase. Negative imaginary zero and subnormal imaginary values decline admission. Clippy retains 18 prior warnings. Packing uses one exclusive slice conversion, with compile-time assertions on both field offsets, size and alignment of the repr(C) complex type. Miri was unavailable on the installed stable toolchain. The WebAssembly build retains ordinary complex storage. Node 22.16.0 checked the exported bytes of amplitudes and shots for 225 prefixes with the [portable adapter](matrix-pairs.md) and INCLUDE_PHASE=1. Browser interaction was outside this check.

Apple M1 Max. Apply [the reverse patch](real-runs-baseline.patch) to a separate copy of the measured checkout. Build in independent target directories. The script uses the current [H₂ environment](../chemistry-readout/trial-sweep.md#verification-and-replay). Run these from the source roots of the respective builds, then compare from the candidate.

```sh
bench=docs/benchmarks/dense-crossover
python "$bench/compare_real_runs.py" build /tmp/real-before
python "$bench/compare_real_runs.py" build /tmp/real-after
mkdir -p /tmp/real-results
python "$bench/compare_real_runs.py" /tmp/real-before /tmp/real-after /tmp/real-results
```
