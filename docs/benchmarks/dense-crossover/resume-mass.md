# Resuming the ordered norm within a tile

The [subsequent worker comparison](small-pools.md) measures the crossover and extends fused pair updates to pools of two and three workers.

December 5, 2026. Follow-up to the [segmented predictor](segment-mass.md). The [native grouped solver](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs) updates amplitudes on workers, predicts the rounded sum of squared magnitudes for each tile of 1,024 values, repairs exponent estimates in parallel and combines the results in order. A prediction can fail during that last combination even when it starts at the correct exponent, since the sum can grow across a power of two. Recalculating those entire tiles in address order was a serial cost.

## Counts before the change

Three seeds per width and family, four workers, one evolution per seed. Columns count fused updates, updates without repairs, total tiles, tiles dispatched for repair, predictions declined with a matching base before repair, and tiles requiring a full ordered fold after repair. The two decline columns can overlap. The [diagnostic](resume-probe.patch) computed the true incoming sums separately and checked each final norm against the scalar fold. The instrumentation is absent from the timing builds.

| Wires | Family | Updates | No repairs | Tiles | Sent for repair | Matching base declined | Final folds |
|---:|---|---:|---:|---:|---:|---:|---:|
| 16 | boundary | 338 | 261 | 21632 | 186 | 1705 | 1785 |
| 16 | exchange | 450 | 272 | 28800 | 950 | 1300 | 1489 |
| 16 | matrix | 450 | 352 | 28800 | 369 | 2497 | 2639 |
| 18 | boundary | 344 | 253 | 87680 | 823 | 2598 | 2749 |
| 18 | exchange | 456 | 203 | 116352 | 4289 | 1837 | 2271 |
| 18 | matrix | 456 | 317 | 116352 | 1658 | 3322 | 3612 |
| 20 | boundary | 350 | 213 | 351872 | 6872 | 3174 | 3528 |
| 20 | exchange | 462 | 164 | 466560 | 21477 | 2402 | 3114 |
| 20 | matrix | 462 | 269 | 466560 | 8902 | 4137 | 4734 |

## Algorithm

The last fold reuses the [ordered norm](../../../crates/quantsim_core/src/core/grouped/mass.rs) starting at the actual incoming sum. Within a failed tile it processes 32 values at a time. A short block that stays at the same binary spacing and has no rounding ties can be applied by adding its exact increment in units of that spacing. The check runs four independent lanes from adjacent starting values at the bottom of the interval. A tie causes even separation in its lane, which persists at the fixed spacing. Adjacent endpoints certify parity independence. Each lane and the total increment must fit the spacing interval. Positive terms make the running total monotone. When any check fails, the original scalar addition order is used for that block, then the next block starts at the newly known sum. Subnormals and nonfinite starts take the scalar path. The arithmetic assumes binary64 round-to-nearest-even with gradual underflow. This uses the existing algorithm with a nonzero start and keeps amplitudes intact. There are no new allocations, tasks, or circuit recognizers.

In local trials, skipping repairs slowed the exchange case. Reducing the outer tile size improved some 16-wire cases and lost ground at 18. Short blocks of 32 and 64 were close in the fallback sweep over 16–256 values. We chose 32, matching a block size already used for canonicalization. The outer tile size and worker policy stay unchanged. Adding a second use of the read-only block check initially caused an out-of-line call in the original sequential loop in the optimized ARM build. Inlining the check removed that call. The sequential measurements below include this change. The WebAssembly algorithm stays sequential.

## Native grouped evolution

Median milliseconds before / after, excluding construction, export and sampling. Three seeds × four paired rounds with alternating build and worker order on Apple M1 Max, release Rust. Only the fused pair update with at least four workers and factors of at least 16 wires can enter the new fallback. The smaller cases and worker counts serve as controls. These medians describe this host and workload. [Raw samples](resume-native.csv)

| Family | Wires | 1 worker | 2 workers | 4 workers | 8 workers |
|---|---:|---:|---:|---:|---:|
| boundary | 12 | 0.544 / 0.544 | 0.546 / 0.542 | 0.543 / 0.544 | 0.547 / 0.545 |
| boundary | 15 | 3.962 / 3.958 | 3.982 / 3.956 | 3.973 / 3.955 | 3.973 / 3.959 |
| boundary | 16 | 7.304 / 7.269 | 6.657 / 6.604 | 4.662 / 3.845 | 8.984 / 6.194 |
| boundary | 17 | 13.996 / 13.939 | 12.886 / 12.928 | 8.312 / 6.417 | 12.404 / 9.738 |
| boundary | 18 | 28.656 / 28.538 | 22.167 / 21.997 | 15.141 / 11.824 | 17.085 / 15.860 |
| boundary | 20 | 114.964 / 117.378 | 88.753 / 87.953 | 53.806 / 50.996 | 44.046 / 43.189 |
| matrix | 10 | 0.353 / 0.354 | 0.351 / 0.354 | 0.355 / 0.353 | 0.355 / 0.354 |
| matrix | 12 | 1.118 / 1.119 | 1.115 / 1.118 | 1.121 / 1.121 | 1.120 / 1.120 |
| matrix | 15 | 8.054 / 8.041 | 8.032 / 8.035 | 8.034 / 8.081 | 8.047 / 8.043 |
| matrix | 16 | 14.491 / 14.440 | 10.093 / 10.119 | 7.220 / 5.234 | 10.754 / 7.168 |
| coupled | 4 | 0.038 / 0.038 | 0.038 / 0.038 | 0.038 / 0.038 | 0.038 / 0.037 |
| coupled | 10 | 0.293 / 0.293 | 0.296 / 0.296 | 0.295 / 0.296 | 0.296 / 0.296 |
| coupled | 16 | 11.457 / 11.446 | 8.600 / 8.610 | 5.637 / 4.473 | 9.859 / 6.564 |
| coupled | 18 | 44.375 / 44.409 | 31.025 / 31.029 | 17.716 / 14.710 | 17.236 / 15.000 |
| exchange | 10 | 0.282 / 0.284 | 0.286 / 0.285 | 0.286 / 0.286 | 0.284 / 0.284 |
| exchange | 12 | 0.893 / 0.892 | 0.889 / 0.892 | 0.898 / 0.896 | 0.896 / 0.895 |
| exchange | 16 | 11.874 / 11.844 | 8.593 / 8.583 | 4.782 / 4.397 | 7.752 / 5.705 |
| exchange | 18 | 44.735 / 44.846 | 31.047 / 31.053 | 16.068 / 14.240 | 17.069 / 13.814 |
| exchange | 20 | 177.872 / 177.415 | 119.101 / 119.676 | 60.166 / 58.056 | 44.843 / 44.160 |

At 16 wires the mixed case improves by 18% with four workers and 31% with eight. The four-worker run still finishes earlier. At 20 wires eight workers lead, with a smaller gain of about 2% over baseline. The 20-wire one-worker mixed control was 2.1% slower, although it never enters the new fallback. The initial implementation without inlining slowed the 16-wire one-worker case by 11%. After inlining its time is within 1% of baseline. The peak measurements below fluctuate, including a 2 MiB increase for the four-worker 16-wire mixed control. No consistent memory reduction was observed.

## Peak memory

Four paired rounds, first call and median warm calls in ms, largest process peak RSS in MiB, before / after. Numeric cases add CX operations to a GHZ fanout that alternately split off and rejoin a leaf. Mixed uses seed 311. Pairs are disjoint. [Protocol](schedule.md#first-use-warm-use-and-peak-rss) · [Samples including two workers](resume-short.csv)

| Wires | Case | Workers | First | Warm | Peak |
|---:|---|---:|---:|---:|---:|
| 512 | pairs | 4 | 0.104 / 0.106 | 0.086 / 0.086 | 2.44 / 2.45 |
| 16 | 0 | 4 | 0.389 / 0.374 | 0.168 / 0.172 | 6.59 / 6.59 |
| 16 | 1 | 4 | 0.477 / 0.479 | 0.240 / 0.239 | 4.66 / 4.67 |
| 16 | 16 | 4 | 1.693 / 1.687 | 1.428 / 1.451 | 6.77 / 6.78 |
| 16 | mixed | 4 | 4.565 / 3.980 | 4.235 / 3.607 | 4.88 / 6.89 |
| 16 | mixed | 8 | 9.190 / 6.752 | 8.772 / 5.929 | 7.02 / 7.05 |
| 20 | mixed | 4 | 54.943 / 53.062 | 53.169 / 51.528 | 37.00 / 35.06 |
| 20 | mixed | 8 | 47.007 / 45.967 | 44.577 / 43.342 | 39.17 / 39.12 |

## Checks and replay

All 379 native core tests passed at four workers. A dedicated test compares resumed sums bitwise with the scalar fold for both starting parities, a spacing boundary, subnormals, overflow, tails and unchanged signed zeros in the input. The native comparison matched full exports of 10,073,136 amplitudes and 14,592 seeded shots across 57 circuits at each worker count. The short controls matched at two, four and eight workers. The [portable sweep](resume-web.csv) matched 189 prefixes. Clippy reported 18 prior warnings. The [H₂ comparison](../chemistry-readout/layout-loads.md) checks amplitude digests and energies for the public API on smaller circuits with geometry workers. Other CPU architectures were not timed.

Apply [the baseline patch](resume-baseline.patch) in a separate copy before the [scheduling replay](schedule.md#verification-and-replay) for native, short and portable comparisons. For the counts, apply the diagnostic patch to the baseline and build repeat_factors.rs as described in [the predictor experiment](segment-mass.md#verification-and-replay). Run with four workers, width 16, 18 or 20, zero timed repetitions and one family at a time. The warmup emits one diagnostic row per fused gate on standard error with tile count, stride, repair count, wrong base count, matching base declines, nonzero additions with nonzero starts, and final folds.
