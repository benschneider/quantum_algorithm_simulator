# Fused pair updates in small native pools

The [subsequent phase gate comparison](phase-runs.md) measures a shared split check and traversal of selected addresses.

December 5, 2026. The [resumed norm comparison](resume-mass.md) left a gap at 16 wires between four and eight workers. We profiled the stages of the grouped update, tried varying the amount of work per task and included two- and three-worker pools in the fused kernel. The last change improved performance in those small pools. Four and eight workers still take the same path. The runtime respects the caller's pool and creates no extra threads.

## Dispatch

The [pair update](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs) fuses the gate application and prediction of the ordered sum of squared magnitudes on the same worker. A native pool with at least two workers can now use it for a factor of 16 or more wires. At 16 and 17 wires fusion requires execution inside the pool. An external caller runs the first eligible update on the established path and can hand off the remaining columns at the existing scheduling boundary. At 18 wires fusion can start immediately. The threshold applies to an individual factor, even in a very wide circuit. The standalone parallel sum and tensor join still require at least four workers and 18 wires. The single-worker and WebAssembly policies are unchanged. Existing tile metadata is now allocated in the fused path on two and three workers. Gate arithmetic, normalization order and the array of amplitudes are unchanged.

## Evolution time

Median milliseconds before / after, three seeds × four paired rounds on an Apple M1 Max, release build. Each round alternates build and worker order. The timer covers grouped evolution, excluding construction, export and sampling. [Full timings](pool-tuned.csv)

| Family | Wires | 1 worker | 2 workers | 3 workers | 4 workers | 8 workers |
|---|---:|---:|---:|---:|---:|---:|
| boundary | 12 | 0.543 / 0.544 | 0.548 / 0.544 | 0.543 / 0.543 | 0.541 / 0.545 | 0.544 / 0.544 |
| boundary | 15 | 3.982 / 3.960 | 3.973 / 3.959 | 3.955 / 3.955 | 3.954 / 3.961 | 3.956 / 3.955 |
| boundary | 16 | 7.239 / 7.263 | 6.642 / 4.763 | 7.874 / 4.440 | 3.842 / 3.894 | 6.048 / 6.088 |
| boundary | 17 | 13.912 / 13.894 | 12.778 / 8.530 | 11.803 / 7.561 | 6.284 / 6.255 | 9.630 / 9.272 |
| boundary | 18 | 28.597 / 28.511 | 22.052 / 17.445 | 20.359 / 14.985 | 11.985 / 11.793 | 15.621 / 15.851 |
| boundary | 20 | 114.456 / 114.459 | 88.279 / 69.563 | 80.432 / 61.891 | 51.505 / 50.940 | 43.254 / 43.684 |
| matrix | 10 | 0.354 / 0.355 | 0.355 / 0.353 | 0.353 / 0.353 | 0.353 / 0.354 | 0.354 / 0.355 |
| matrix | 12 | 1.117 / 1.119 | 1.119 / 1.120 | 1.117 / 1.117 | 1.120 / 1.121 | 1.119 / 1.121 |
| matrix | 15 | 8.060 / 8.046 | 8.041 / 8.039 | 8.064 / 8.041 | 8.050 / 8.045 | 8.041 / 8.037 |
| matrix | 16 | 14.448 / 14.436 | 10.114 / 8.317 | 10.941 / 6.837 | 5.419 / 5.205 | 7.243 / 6.828 |
| coupled | 4 | 0.038 / 0.038 | 0.038 / 0.038 | 0.037 / 0.038 | 0.038 / 0.038 | 0.038 / 0.038 |
| coupled | 10 | 0.293 / 0.294 | 0.293 / 0.296 | 0.295 / 0.295 | 0.295 / 0.295 | 0.297 / 0.295 |
| coupled | 16 | 11.438 / 11.473 | 8.642 / 6.922 | 9.799 / 5.781 | 4.518 / 4.477 | 6.853 / 6.606 |
| coupled | 18 | 44.325 / 44.731 | 31.017 / 24.636 | 27.470 / 20.240 | 14.676 / 14.704 | 14.999 / 14.878 |
| exchange | 10 | 0.281 / 0.284 | 0.282 / 0.283 | 0.284 / 0.284 | 0.287 / 0.285 | 0.284 / 0.288 |
| exchange | 12 | 0.881 / 0.892 | 0.889 / 0.893 | 0.894 / 0.895 | 0.899 / 0.894 | 0.895 / 0.895 |
| exchange | 16 | 11.850 / 11.843 | 8.649 / 6.985 | 10.045 / 5.897 | 4.434 / 4.432 | 6.164 / 5.736 |
| exchange | 18 | 44.725 / 44.677 | 31.042 / 24.875 | 28.023 / 19.965 | 14.368 / 14.397 | 13.761 / 13.427 |
| exchange | 20 | 178.681 / 177.985 | 119.414 / 97.990 | 99.496 / 76.395 | 58.032 / 58.386 | 44.110 / 44.053 |

The two-worker mixed case improves by 28% at 16 wires and 21% at 20. The three-worker case improves by 44% and 23% respectively. Reductions also appear for matrix, coupled and exchange fixtures. Timing differences at one, four and eight workers are controls for build and measurement variation. For the mixed case four workers lead at 18, and eight lead at 20. For exchange eight already lead at 18. We kept worker count under the caller's control.

## Four versus eight workers

Instrumented mixed case, means in ms over three seeds with four measured evolutions after one warmup per seed. The first stage includes dispatch, pair traversal, tile prediction and synchronization. Other time includes all operations outside the timed stages and instrumentation overhead. These are wall-clock intervals. The profile is separate from the paired release measurements. [Stage samples](pool-times.csv) · [Instrumentation patch](pool-probe.patch)

| Wires | Workers | Update and predict | Prepare repairs | Repair | Combine | Other | Total |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 4 | 1.914 | 0.015 | 0.045 | 0.362 | 1.488 | 3.824 |
| 16 | 8 | 3.407 | 0.026 | 0.109 | 0.398 | 2.362 | 6.303 |
| 18 | 4 | 7.516 | 0.050 | 0.117 | 0.649 | 4.537 | 12.869 |
| 18 | 8 | 7.665 | 0.071 | 0.186 | 0.773 | 6.694 | 15.389 |
| 20 | 4 | 29.726 | 0.206 | 0.760 | 1.316 | 19.763 | 51.770 |
| 20 | 8 | 20.382 | 0.215 | 0.779 | 1.332 | 20.236 | 42.943 |

With eight workers at 16 wires, the first stage takes 1.49 ms longer and work outside the fused stages takes 0.87 ms longer. The repair and final combination account for little of the difference. At 18 wires the first stage is close and the work outside it still trails. At 20 wires the first stage saves 9.34 ms and the other intervals are close. This localizes the difference. These wall-clock measurements cannot separate scheduling, cache effects and processor placement. Trying a larger minimum task size of 4, 8, 16 or 32 tiles gave no consistent gain over the original at four workers and slowed eight-worker runs. In the 16-wire exchange case the warm median with eight workers rose from 5.58 ms with a minimum of one tile to 9.36 ms with sixteen. The final implementation retains the original task size.

## Short circuits and intermediate widths

Median warm ms at two and three workers before / after, then current times at four and eight. Last column is maximum timing-process RSS in MiB at two workers before / after. Mixed uses seed 311. Numeric labels count CX gates after fanout, alternately splitting and rejoining one wire. The pairs case has disjoint Bell pairs. Four rounds, each with a first call then ten warm calls or three for the 18–20 wire mixed cases. [All first, warm and peak measurements](pool-extended.csv)

| Wires | Case | 2 workers | 3 workers | 4 workers | 8 workers | Peak at 2 |
|---:|---|---:|---:|---:|---:|---:|
| 512 | pairs | 0.090 / 0.089 | 0.089 / 0.089 | 0.090 | 0.090 | 2.47 / 2.47 |
| 16 | 0 | 0.164 / 0.163 | 0.190 / 0.195 | 0.193 | 0.195 | 4.64 / 4.64 |
| 16 | 1 | 0.237 / 0.236 | 0.304 / 0.297 | 0.304 | 0.307 | 4.64 / 6.59 |
| 16 | 16 | 1.991 / 1.654 | 2.147 / 1.534 | 1.479 | 1.912 | 4.67 / 4.77 |
| 16 | mixed | 6.584 / 4.749 | 7.608 / 4.381 | 3.605 | 5.574 | 4.78 / 4.83 |
| 17 | mixed | 12.574 / 8.463 | 11.392 / 7.568 | 6.177 | 9.577 | 6.78 / 6.86 |
| 18 | mixed | 21.370 / 16.379 | 19.780 / 14.366 | 11.562 | 15.873 | 10.69 / 10.77 |
| 19 | mixed | 41.244 / 33.081 | 36.805 / 28.302 | 22.442 | 24.928 | 18.70 / 18.86 |
| 20 | mixed | 87.862 / 74.623 | 79.622 / 62.108 | 52.794 | 43.164 | 34.73 / 38.81 |

For mixed seed 311 the four-to-eight-worker crossover falls between 19 and 20 wires in all four paired rounds. Four workers finish in 22.44 ms at 19 wires against 24.93 ms with eight. At 20 the respective times are 52.79 and 43.16 ms. The crossover varies with the circuit family. The very short prefixes show little timing change, while repeated splitting improves with both small pools. Peak RSS for the two-worker mixed case at 20 wires rose from 34.73 to 38.81 MiB. The four candidate peaks ranged from 36.81 to 38.81 MiB. This is a measurable process memory tradeoff. The timing runs cannot attribute it to specific allocations.

## Verification and replay

All 380 native core tests passed. The new test checks use of the fused path within pools of one, two and three workers at 15, 16 and 18 wires and confirms every amplitude bit and the ordered norm against serial rotations across low, tile-sized and high strides. All 57 native fixtures matched across both builds and all five worker counts, including 10,073,136 amplitudes and 14,592 seeded shots per configuration. The extended controls separately match full mixed exports and seeded shots from 16 to 20 wires. The [WebAssembly comparison](pool-web.csv) matched 189 prefixes. The [H₂ control](pool-h2.csv) reproduced all 371,712 trial amplitudes by digest and 18 energies at one, three and nine geometry workers. Its 10- and 12-wire circuits stay below the fused threshold. Clippy reported 18 prior warnings. Timing applies to this host and the selected fixtures.

Apply the [baseline patch](pool-baseline.patch) in a separate copy and follow the [scheduling replay](schedule.md#verification-and-replay). Pass `--threads 1 2 3 4 8` to compare_factors.py and `--threads 2 3 4 8 --mixed-widths 16 17 18 19 20` to compare_schedule.py. Default driver settings for older measurements are unchanged. For the profile apply the instrumentation patch to the baseline and build repeat_factors.rs as in the [segment comparison](segment-mass.md#verification-and-replay). Set RAYON_NUM_THREADS to the pool size and pass the width followed by `4 boundary`. Standard error gives the gate count and nanoseconds in each of the first four stages per evolution, including warmups. Standard output gives total times in milliseconds excluding warmups.
