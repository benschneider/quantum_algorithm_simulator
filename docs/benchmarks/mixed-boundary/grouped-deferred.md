# Single-worker normalization in grouped evolution

A 22-wire grouped factor occupies 64 MiB. With one worker, Quantsim summed its squared norm and made another pass dividing each amplitude whenever the norm differed from one. The native pair kernels already support reading the rounded quotient directly as input to the next compatible gate. This change uses that support with one worker as well as multiple workers. The simulator still computes each norm in address order. A split, a different factor, an incompatible gate or the end of the requested prefix materializes any pending division.

## Matched timings

The five-round mixed fixture uses seed 53 and one native CPU worker. Each entry is the median of seven fresh release processes on an M1 Max, alternating revision order, on December 3, 2026. Total time includes automatic planning, execution and the original 256 indexed amplitude queries. Both builds selected grouped. [Raw trials](grouped-deferred-trials.csv)

| Wires | Gates | Before (ms) | After (ms) | Faster pairs | Peak process RSS before / after (MiB) |
|---:|---:|---:|---:|---:|---:|
| 16 | 235 | 26.03 | 21.95 | 7/7 | 4.05 / 4.08 |
| 18 | 265 | 93.25 | 80.98 | 7/7 | 8.08 / 8.11 |
| 22 | 324 | 1,820.82 | 1,558.84 | 6/7 | 88.19 / 88.20 |

The 22-wire pair medians differ by 14.4%. One candidate trial was slower than its paired baseline. The two executables in this comparison were built from the same core snapshot with only the dense-pair division policy changed. [Independent Qulacs timings on the integrated solver](README.md)

## Where execution time went at 22 wires

These are separate runs with timers inside the actual grouped executor. Each row is the median of five process totals. Independent column medians need not sum to the median total. Times exclude readout, authored-circuit construction and process launch. [Per-process stage measurements](grouped-deferred-stages.csv)

| Timed work | Before (ms) | After (ms) |
|---|---:|---:|
| Update amplitude pairs | 583.72 | 736.33 |
| Sum squared amplitudes in address order | 783.97 | 779.52 |
| Finish normalization, including division and the separability precheck | 427.42 | 0.19 |
| Other gate work and timer overhead | 48.73 | 49.48 |
| All grouped gates | 1,843.84 | 1,561.09 |

The division moved into pair updates. Avoiding a separate memory pass saves time while preserving the rounded f64 value of each component. Ordered norm summation consumed about half of the updated gate time. The profile measures elapsed time and does not establish memory-bandwidth saturation.

## Correctness and reproduction

For each width, all complex amplitude bits matched between the prior single-worker executable, the updated single-worker run and an updated four-worker run. At each width, all 512 ordered shots for each seed (42, 159 and 1027) also matched. Against independent Qulacs complex128 evolution, the largest physical amplitude errors across the full vectors were 3.14 × 10⁻⁹ at 16, 1.28 × 10⁻⁹ at 18 and 4.22 × 10⁻¹⁰ at 22 wires. Together these checks cover 4,521,984 addresses. The single-worker core regression compares against eager division across successive gates, a spectator operation and final readout. [Regression](../../../crates/quantsim_core/src/core/grouped/dense.rs)

The [fixture and build driver](run.py) and [worker](worker.rs) use the same gate and address files for both builds. For stage timings, apply the [timing patch](grouped-deferred-profile.patch) in a scratch copy of the current source and rebuild the worker. Set `QUANTSIM_PROFILE_EAGER=1` at compile time to use the earlier division policy. Omit it when compiling the updated worker. Run each executable with `RAYON_NUM_THREADS=1`. Its stderr records gate, pair update, norm sum and normalization-finish times in nanoseconds. Sum each stage per process and subtract the three timed inner stages from all gate time for the residual. Use uninstrumented executables for end-to-end comparisons.
