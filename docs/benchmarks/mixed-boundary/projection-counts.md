# Counting distinct output addresses during planning

December 5, 2026. The [shared planning allowance](search-budget.md) helped when a reduced contraction order won late. Searching additional orders also added 5–9 ms to the two 1,024-query batches where compact evolution still won. This experiment keeps the search and measures the cost of counting output keys when scoring an order. The [patch sequence](block-history.md) restores this experiment from the current checkout.

## Why the counter matters

For each intermediate, the planner needs the number of distinct requested bit strings on the subset of output wires that affect the tensor. This number determines its cache footprint and the work shared across queries. It is memoized per subset. A new subset on an irregular batch required inserting every distinct input address masked to that subset into a hash set of 128-bit values. The same cost can recur hundreds of times across the two searches.

The [updated counter](../../../crates/quantsim_core/src/core/compact/blocks/plan/distinct.rs) keeps two-byte indices into the existing sorted array of unique addresses. For each masked key it chooses a slot by mixing both 64-bit halves. An occupied slot is checked by projecting the full original address at that index. Only exact equality counts as a duplicate. An empty slot adds one distinct value. Consecutive equal keys are skipped. If sixteen consecutive slots fail to resolve a key the counter recomputes the entire set with the previous hash set, including all earlier values. The slot array has four times the next power of two of the maximum possible distinct count. Its payload is at most 32 KiB at 4,096 queries. The standard set may allocate additional memory on the collision fallback. Scratch is reused across masks and released when the search ends.

The upper bound is the smaller of the unique address count and the number of patterns on the varying wires of the mask. Reaching it ends the count exactly. If the mask includes every varying wire, all unique addresses stay distinct. Constant and complete-cube batches retain their existing shortcuts. Every uncached probe still charges the full unique address count against the existing 4,194,304-probe allowance, even when counting ends early. Once the budget runs out, the old upper-bound behavior is preserved. Consequently the count map, order scores, cache layout, number of attempts and numerical evaluation order stay unchanged.

## Profile

The table compares the original set, the set with an early exit and adjacent duplicate check, and the new index table, in that order. Milliseconds are medians of the sum across original and reduced searches per call. Four alternating fresh-process rounds per build, four workers configured. The timer for a new mask covers counting after a cache miss within the probe allowance. The search timer includes network validation, the entire order search and its scoring, including timer overhead. It excludes gate compilation, output mapping, numerical contractions and compact fallback execution. Counts of masks and charged probes are summed across both searches. [Raw profile with per-pass order counts and mask sizes](projection-counts-profile.csv)

| Seed | Queries | Masks | Charged probes | Counting (ms), set / early exit / indices | Planning (ms), set / early exit / indices |
|---:|---:|---:|---:|---:|---:|
| 1209 | 256 | 810 | 207,360 | 3.43 / 2.77 / 0.64 | 11.20 / 10.86 / 8.45 |
| 1209 | 1024 | 827 | 846,848 | 12.08 / 10.27 / 2.04 | 20.01 / 18.56 / 10.00 |
| 1209 | 4096 | 820 | 3,358,720 | 47.09 / 30.45 / 6.76 | 55.31 / 38.91 / 14.98 |
| 1210 | 256 | 500 | 128,000 | 2.07 / 1.66 / 0.38 | 8.11 / 7.88 / 6.40 |
| 1210 | 1024 | 686 | 702,464 | 10.80 / 9.00 / 1.79 | 19.44 / 17.81 / 10.36 |
| 1210 | 4096 | 679 | 2,781,184 | 38.63 / 27.01 / 5.99 | 47.42 / 36.07 / 14.77 |

## Public lookup

Each cell gives the previous planner with the shared allowance / the same planner with the index table. Both use the same tensor memory limits. Timings include planning and numerical execution, excluding fixture parsing and output serialization. Each 22-wire, 324-gate fixture was evaluated in four alternating fresh-process pairs at four workers on an Apple M1 Max with release Rust 1.99.1, based on d845f84. Peak RSS is the largest process high-water mark in each group. The error is the maximum absolute complex difference from a fresh Qulacs 0.6.14 run. All methods and output bytes matched between builds. [Batch measurements](projection-counts-batches.csv)

| Seed | Batch | Method | Time (ms) | Peak RSS (MiB) | Qulacs error |
|---:|---|---|---:|---:|---:|
| 1209 | scattered-1 | Blocks | 4.1 / 4.2 | 12.6 / 12.4 | 2.45e-18 / 2.45e-18 |
| 1209 | scattered-32 | Blocks | 30.7 / 30.6 | 57.1 / 54.1 | 4.66e-18 / 4.66e-18 |
| 1209 | scattered-128 | Blocks | 63.0 / 62.1 | 47.0 / 50.8 | 6.65e-18 / 6.65e-18 |
| 1209 | scattered-256 | Blocks | 59.5 / 56.8 | 39.0 / 37.9 | 7.25e-18 / 7.25e-18 |
| 1209 | scattered-512 | Blocks | 91.2 / 86.3 | 48.4 / 47.9 | 7.25e-18 / 7.25e-18 |
| 1209 | scattered-1024 | Compact | 212.6 / 193.4 | 124.0 / 124.0 | 3.36e-10 / 3.36e-10 |
| 1209 | scattered-4096 | Compact | 242.0 / 203.5 | 124.4 / 124.3 | 5.23e-10 / 5.23e-10 |
| 1209 | clustered-256 | Blocks | 10.0 / 10.0 | 24.6 / 24.5 | 4.61e-18 / 4.61e-18 |
| 1209 | duplicates-256 | Blocks | 14.3 / 14.3 | 41.7 / 41.2 | 3.22e-18 / 3.22e-18 |
| 1210 | scattered-1 | Blocks | 2.7 / 2.7 | 11.3 / 10.8 | 4.98e-19 / 4.98e-19 |
| 1210 | scattered-32 | Blocks | 37.3 / 37.3 | 50.0 / 51.6 | 5.65e-18 / 5.65e-18 |
| 1210 | scattered-128 | Blocks | 65.2 / 64.5 | 58.1 / 58.2 | 7.58e-18 / 7.58e-18 |
| 1210 | scattered-256 | Blocks | 70.2 / 68.3 | 52.1 / 48.5 | 5.36e-18 / 5.36e-18 |
| 1210 | scattered-512 | Compact | 205.8 / 194.8 | 124.1 / 124.0 | 2.94e-10 / 2.94e-10 |
| 1210 | scattered-1024 | Compact | 206.5 / 199.6 | 124.2 / 124.2 | 3.60e-10 / 3.60e-10 |
| 1210 | scattered-4096 | Compact | 240.9 / 200.3 | 124.4 / 124.3 | 4.26e-10 / 4.26e-10 |
| 1210 | clustered-256 | Blocks | 67.9 / 68.2 | 46.4 / 45.5 | 1.31e-17 / 1.31e-17 |
| 1210 | duplicates-256 | Blocks | 23.2 / 23.1 | 49.8 / 49.5 | 5.65e-18 / 5.65e-18 |

## Cost relative to the earlier fixed retry

A separate six-round comparison includes the earlier twelve-order retry with the original set, the shared allowance with that set, and the shared allowance with indices. All three builds return identical compact amplitudes in these cases. This comparison measures whether the faster counter offsets the cost of unsuccessful extra orders. Median milliseconds at four workers, including the compact solve. [Three-way samples](projection-counts-fixed.csv)

| Seed | Queries | Fixed retry, set | Shared allowance, set | Shared allowance, indices |
|---:|---:|---:|---:|---:|
| 1209 | 1024 | 199.4 | 206.4 | 195.8 |
| 1209 | 4096 | 217.1 | 237.4 | 202.1 |
| 1210 | 1024 | 201.3 | 205.5 | 197.5 |
| 1210 | 4096 | 217.5 | 238.1 | 201.8 |

## Verification

406 native core tests passed. Tests compare projected counts against a set over 128-bit masks, changing table sizes, the maximum batch size, the highest bit, deliberate wraparound collisions and reusing scratch after the collision fallback. The [differential harness](check_order_equivalence.py) imported the previous counter and order function into an isolated build. Across 35 networks, four batch sizes and 128 attempts spanning all four priorities, all 13,320 completed orders matched score bits, peak size, merge sequence, axes, masks and cache modes. All 4,600 rejected orders matched. Counts and remaining probe budgets matched after every attempt, including deliberately limited budgets. The earlier 13,440-order comparison also passed with its original set counter. Both checks share the unchanged priority definitions with the new planner.

The [digest replay](projection-counts-digests.csv) covers the 44 circuits from the previous independent Qulacs comparison at one and four workers. All 11,264 complex amplitudes and 33,792 seeded shots per worker count matched the saved SHA-256 digests, including the selected method. Qulacs was run afresh on the two main fixtures at all batch sizes. The WebAssembly release build in Node 22.16.0 selected blocks for each 256-query fixture and matched Qulacs within 6.81 × 10⁻¹⁸ and 6.96 × 10⁻¹⁸. Browser interaction and deployment were outside these checks. Clippy retained 18 existing warnings.

## Replay

Apply the [reverse patch](projection-counts-baseline.patch) to a disposable copy to recreate the original counter. Follow the [native worker build instructions](output-boundary.md#verification-and-replay) on the baseline and candidate. For the fixed retry build, apply the [allowance reverse patch](search-budget-baseline.patch) to another copy of the original counter. Build separate profile workers with the [baseline instrumentation](projection-counts-before.patch) and [candidate instrumentation](projection-counts-after.patch) applied to the respective copies. For the early-exit control apply the [simple counter patch](projection-counts-simple.patch) on top of the instrumented baseline. Use the NumPy and Qulacs environment.

```sh
bench=docs/benchmarks/mixed-boundary
RAYON_NUM_THREADS=4 python "$bench/trace_projection_counts.py" "$profile_before" "$profile_simple" "$profile_after"
python "$bench/check_search_budget_batches.py" "$before" "$after" --wide
python "$bench/check_search_budget_batches.py" "$before" "$after" --fixed "$fixed"
python "$bench/check_projection_digests.py" "$after"
python "$bench/check_order_equivalence.py" "$baseline_tree/crates/quantsim_core/src/core/compact/blocks/plan.rs"
python "$bench/check_output_boundary_web.py" 1209
python "$bench/check_output_boundary_web.py" 1210
```
