# Running independent contractions together under a shared memory cap

2026-12-05 · The [work allowance study](../allowance/README.md) recovered all 6,144 edge terms on each of three 4,096-wire graphs. On seed 1259, the time for the second binding grew from 309 ms at 128 MiB to 1,024 ms at 32 MiB with the same eight workers. This experiment changes how independent plans share numerical storage. Their operations, conditioning choices, work limits and returned order are unchanged. It applies to the opt-in [parity batch](../../../../crates/quantsim_core/src/core/parity_network/batch.rs).

## The scheduling problem

The original schedule groups plans by the number of copies of their buffer that fit inside the shared arena. It distributes jobs in each group by estimated work, and waits for the whole group before starting the next. Seed 1259 has two unusually long jobs. One needs 7.73 MiB and the other 6.02 MiB, so the 32 MiB budget puts them in groups of four and five lanes respectively. In the saved lane profile the two jobs took 228 and 250 ms. The other four lanes in the second group finished within 34 ms. There is room to run the two expensive jobs concurrently.

The new planner computes the original groups, with individual lane capacities. It estimates the time of each lane as the sum of the input visits of its jobs and the time of a group as its longest lane. If there is more than one group, it tries first-fit packing in descending visit order. Each group is started by a long job. The planner adds lanes and fills time in existing lanes when the sum of the lane capacities fits the arena and the estimated duration stays within that of the first job. It searches the most recent 64 groups, bounding the scan for long job lists. If packing increases the number of groups, the planner checks whether the area bound described below exceeds total work divided by the number of workers, comparing whole visit counts. Extra barriers are considered only when the area bound is larger. Among eligible schedules the lower estimated total duration wins, allowing 8,192 visits per group for dispatch overhead. The overhead and choice between schedules are heuristics. The model treats visits as equally expensive and does not model cache effects or operating system scheduling.

Each lane reserves the maximum workspace of its assigned jobs. One allocation sized for the largest group is reused. The native executor uses disjoint mutable slices of this allocation with Rayon. Every job evaluates its assignments sequentially, and a position map restores the caller's original order. A batch error returns no rows. The next evaluation initializes the active buffers again. One worker and WebAssembly use a single sequential lane. The shared cap covers numerical values and adjoints. It excludes plan metadata, result gradients, temporary indices, small product buffers and the runtime.

## Profile at 32 MiB

One disposable instrumented run per schedule and seed with eight workers, timing the second binding. [Lane records](lanes.csv) include the number of jobs, visits, storage and elapsed time. Average active lanes is the sum of lane durations divided by the sum of group durations. It counts elapsed time inside a contraction, including any waits for the memory system or OS. It is an estimate of overlap. Hardware CPU utilization was not measured.

The area bound is the sum of each job's visits times its required buffer size divided by the arena size. If one visit takes a unit of time and the buffer is held throughout a job, the total buffer space times schedule duration must cover this area. This is a lower bound in the constant-time model for these particular plans. The estimated span is the sum of the largest lane load of each group. The two columns help distinguish idle periods that can be removed by reordering from a need to make individual jobs smaller.

| Seed | Schedule | Groups | Estimated span, million visits | Area bound, million visits | Measured group time ms | Average active lanes |
|---:|---|---:|---:|---:|---:|---:|
| 311 | before | 8 | 263.32 | 207.93 | 479.33 | 2.92 |
| 809 | before | 8 | 306.03 | 242.30 | 552.45 | 2.86 |
| 1259 | before | 8 | 583.05 | 342.90 | 1028.21 | 2.24 |
| 311 | after | 55 | 218.04 | 207.93 | 415.97 | 3.42 |
| 809 | after | 51 | 253.40 | 242.30 | 484.84 | 3.32 |
| 1259 | after | 54 | 379.50 | 342.90 | 715.34 | 3.27 |

The estimated span after packing is within 4.9%, 4.6% and 10.7% of the corresponding area bound for seeds 311, 809 and 1259. The two long jobs in seed 1259 now start together. Large jobs still reserve their full buffers, so changing their order has limited remaining potential in this model. The [size profile](sizes.csv) shows that jobs needing at least 8 MiB account for 78%, 82% and 63% of total area respectively. A useful next experiment is to measure how one more conditioned bit changes both the buffer size and the total visits of those jobs. That could increase concurrency if storage falls sufficiently to offset extra work.

## Paired comparison

One macOS arm64 machine, Rust 1.99.1, local 0.4.5 development tree based on d845f84. Each trial launches two fresh workers, alternating which build is first. The timing columns give medians of three trials with two parameter settings in each process. An additional process per build reverses the settings to verify all local values at the second binding. Reuse measures the second complete cut objective and its full gradient with the plans and batch allocated. Wall includes graph serialization, process startup, extraction, compilation, both evaluations and reading results. Peak RSS covers the native worker. The 32 and 128 MiB limits apply to the shared numerical arena. Each build uses the same settings for graph extraction, compilation and work limits. Five-layer seeds 809 and 1259 use the [explicit work allowances](../allowance/README.md) required for complete objectives. The baselines in this table are newly measured in the same sweep.

| Wires | Layers | Seed | Workers | Budget MiB | Reuse before / after ms | Wall before / after ms | RSS before / after MiB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 4 | 311 | 8 | 32 | 108.06 / 94.52 | 254.43 / 227.69 | 48.36 / 48.69 |
| 128 | 4 | 311 | 8 | 128 | 51.26 / 49.80 | 145.11 / 145.03 | 135.08 / 120.47 |
| 4096 | 4 | 311 | 8 | 32 | 2.12 / 2.12 | 40.64 / 40.93 | 24.66 / 18.88 |
| 4096 | 4 | 311 | 8 | 128 | 2.15 / 2.13 | 41.07 / 40.89 | 24.62 / 18.86 |
| 4096 | 5 | 311 | 8 | 32 | 478.67 / 419.57 | 1427.47 / 1317.31 | 104.78 / 105.25 |
| 4096 | 5 | 311 | 8 | 128 | 188.12 / 191.48 | 886.01 / 873.79 | 200.41 / 194.50 |
| 4096 | 5 | 809 | 8 | 32 | 553.41 / 482.73 | 1714.49 / 1559.43 | 108.62 / 108.92 |
| 4096 | 5 | 809 | 8 | 128 | 210.06 / 209.70 | 1044.92 / 1031.84 | 204.09 / 193.83 |
| 4096 | 5 | 1259 | 4 | 32 | 818.97 / 740.96 | 2748.92 / 2592.69 | 104.89 / 105.16 |
| 4096 | 5 | 1259 | 8 | 32 | 1022.72 / 714.60 | 2832.73 / 2148.25 | 106.66 / 107.12 |
| 4096 | 5 | 1259 | 8 | 128 | 309.23 / 321.25 | 1313.26 / 1318.83 | 202.19 / 181.56 |

The [paired trials](trials.csv) show the largest improvement on seed 1259 with eight workers at 32 MiB. Reuse takes 30.1% less time, and the two-binding wall time falls 24.2%. Four workers were faster than eight under the original scheduler on this graph. With mixed buffer sizes eight workers are slightly faster. The result at 128 MiB is mixed. Seed 1259's peak RSS falls 20.63 MiB while reuse is 3.9% slower. The area check keeps its original job grouping there. Individual lane sizes and fork/join execution still change. The measurements do not isolate which effect accounts for the difference. The 4,096-wire four-layer control has similar evaluation times and lower RSS.

## Choosing when to pack

The [first pilot](pilot.csv) used the modeled span plus a fixed barrier penalty alone. At 128 MiB, seed 311 slowed from 187.90 to 218.13 ms and seed 809 from 210.09 to 233.77 ms. A second pilot kept the original groups if the modeled idle time was less than half a worker on average. That eliminated the large regressions at 128 MiB on the tuning graphs but slowed a [separate four-layer graph](guard.csv) at 96 MiB from 59.74 to 67.30 ms. The final area check was chosen after seeing that graph. It remains part of the tuning set. Its [final results](held-out.csv) follow.

| Wires | Layers | Seed | Workers | Budget MiB | Reuse before / after ms | Wall before / after ms | RSS before / after MiB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 4 | 809 | 2 | 32 | 197.55 / 197.40 | 469.42 / 468.91 | 46.53 / 46.66 |
| 128 | 4 | 809 | 4 | 48 | 113.27 / 114.19 | 274.45 / 275.42 | 62.83 / 61.45 |
| 128 | 4 | 809 | 8 | 48 | 91.42 / 78.84 | 216.98 / 191.03 | 63.69 / 64.16 |
| 128 | 4 | 809 | 8 | 96 | 59.62 / 61.22 | 159.17 / 160.85 | 111.64 / 106.22 |
| 4096 | 2 | 311 | 8 | 32 | 0.04 / 0.05 | 8.61 / 8.56 | 3.69 / 3.77 |

## Validation after selecting the rule

Two additional 128-wire four-layer workloads were kept out of the scheduler tuning. These graphs had been used in the earlier [planner study](../planning/README.md), which provides independent PyTorch local and total references at both bindings. The [validation trials](validation.csv) check all local values and derivatives against those files and require bit-identical output digests across the two schedulers and three budgets.

| Wires | Layers | Seed | Workers | Budget MiB | Reuse before / after ms | Wall before / after ms | RSS before / after MiB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 128 | 4 | 1209 | 8 | 32 | 239.20 / 204.31 | 537.33 / 473.02 | 48.22 / 48.11 |
| 128 | 4 | 1209 | 8 | 64 | 147.58 / 119.67 | 357.70 / 296.13 | 79.61 / 80.17 |
| 128 | 4 | 1209 | 8 | 96 | 122.16 / 121.92 | 306.53 / 306.80 | 110.16 / 102.77 |
| 128 | 4 | 1259 | 8 | 32 | 78.29 / 61.46 | 197.51 / 164.07 | 47.25 / 48.42 |
| 128 | 4 | 1259 | 8 | 64 | 65.84 / 65.85 | 174.06 / 170.75 | 75.70 / 64.61 |
| 128 | 4 | 1259 | 8 | 96 | 50.08 / 50.04 | 145.65 / 143.33 | 104.97 / 87.61 |

At 32 MiB, both validation workloads improve. At 64 MiB, seed 1209 improves and seed 1259 retains its timing with lower peak memory. At 96 MiB both have similar timings and lower RSS. The tuning graph at 96 MiB still shows a 2.7% slowdown with lower RSS. These tests are specific to the measured graphs and machine. They do not establish a universal optimal threshold.

Across the 88 main, 40 additional tuning and 48 validation processes, the digests cover both totals and all returned local values and derivatives. Each process returns the individual results for the first binding. The reversed runs cover the remaining binding. The five-layer digests match the [work allowance study](../allowance/README.md), which checked the local and total values against independent PyTorch autograd. A regression test checks unequal buffers at their exact combined size, one byte below it and one byte above, with an evaluation error followed by successful reuse. The existing uneven batch tests check output order, signed zero, memory limits and serial equivalence. All 487 core tests with all features, 17 documentation tests and 13 parity checks in WebAssembly passed. Clippy reports 20 warnings outside the parity module. Complete performance runs are native.

## Replay

From the parent directory with NumPy and cached Rust dependencies, build the current worker. In a disposable copy apply [baseline.patch](baseline.patch) at the root and build the previous worker in /tmp/previous. For earlier experiments, apply this reverse patch before reversing other library changes. The lane profile builds both variants itself in temporary directories.

```sh
python batch_sweep.py build /tmp/current
python packing_sweep.py /tmp/previous/worker /tmp/current/worker
python packing_sweep.py /tmp/previous/worker /tmp/current/worker held-out
python packing_sweep.py /tmp/previous/worker /tmp/current/worker validation
python packing_profile.py
python packing_profile.py /tmp/current/worker
python check_wasm.py
```

The [first pilot patch](pilot.patch) removes the extra barrier check. The [second pilot patch](guard.patch) replaces it with a check on average idle lanes. Apply one of these patches directly to the current source in a disposable copy for a pilot build. The final [Rust scheduler](../../../../crates/quantsim_core/src/core/parity_network/batch.rs) uses the area comparison. All tests and patches refer to the local development source.
