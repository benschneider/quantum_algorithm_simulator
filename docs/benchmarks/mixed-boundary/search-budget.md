# Sharing the search allowance between two block networks

December 5, 2026. The [output mapping experiment](output-boundary.md) reduced the number of tensors for shuffled seeds 1209 and 1210 but its twelve-order retry still fell back to compact evolution. Extending the search on their reduced networks found affordable plans. The first wins were at orders 72 and 26. Both fit within the unused portion of the original planning allowance.

The [subsequent address counter](projection-counts.md) measures the cost of scoring these orders. Use the [patch sequence](block-history.md) to restore this experiment from the current checkout.

## Selection rule

The [planner](../../../crates/quantsim_core/src/core/compact/blocks/plan.rs) retains the original cost model. Each order costs an estimated 2 μs per leaf to plan. Both searches start with a minimum of twelve attempts and have a ceiling of 96 each. The original search is unchanged. It returns the estimated planning cost already spent when it finds completed orders but all lose on cost. In that case the order count is known exactly because the cutoff never decreased. If output mapping reduces the network, the retry first uses its original twelve orders. Any winner in that set is returned as before. If all twelve lose, another order is allowed when the accumulated estimated planning cost across both networks, including the proposed order, fits within 4% of the current estimated execution cost. A new winner lowers the cutoff. The rank-20 limit, 32 MiB cache, 64 MiB live tensor limit, projected-key probe budget and structural failure record are unchanged. The 4% test is a cost heuristic on additional orders. Actual planning, output mapping and execution times can differ from their estimates.

| Seed | Fallback estimate (ms) | Original leaves × orders | Reduced leaves | Reduced order allowance | First win | Best score / fallback at 12 → final |
|---:|---:|---:|---:|---:|---:|---:|
| 1209 | 759.1 | 89 × 96 | 87 | 76 | 72 | 1.422 → 0.513 |
| 1210 | 818.4 | 94 × 96 | 89 | 82 | 26 | 1.247 → 0.626 |

For seed 1209, 4% of 759.1 ms is 30.36 ms. The first search consumes 17.09 ms of estimated planning cost. The remaining 13.28 ms covers 76 orders at 174 μs each. Order 72 lowers the cutoff enough to stop immediately. This rule depends on circuit and batch costs. It uses no wall clock or worker count. [Primary trace](search-budget-trace.csv) · [Consecutive validation trace](search-budget-screen.csv)

## Validation

All fixtures have 22 qubits, 324 gates and 256 scattered queries. The first set comprises the 21 existing cases and sixteen new shuffles with seeds 1300–1315. Both motivating cases switch to blocks. All other existing cases and all sixteen new shuffles keep their previous methods and amplitude bytes. Among the sixteen, only 1301 previously used compact evolution. Its best reduced score remains 1.013 times the fallback estimate.

The second validation set screens all 64 consecutive shuffled seeds 1400–1463 using the same generator. The rule and limits stayed fixed. The diagnostic records every candidate count, the best score in the first twelve and the best score at completion. Of the 64, 57 already selected blocks, and seven had previously fallen back. All seven were independently timed and verified, including the five that remain on compact evolution. The screen gives route counts only for the 57 previously successful seeds. Two of the seven moved to blocks. Across the eighty fresh shuffles, coverage increased from 72 to 74. This frequency pertains to the sampled circuit and query distribution.

## Runtime and peak memory

All previous compact fallbacks from the three sets. Each cell gives before / after. Times are medians of four alternating fresh-process pairs on an Apple M1 Max, release Rust 1.99.1, local changes on d845f84. The timer includes the public lookup through selection and execution. Parsing and output serialization are outside the timer. Peak RSS is maximum process high-water mark for four workers across the timing samples. Qulacs 0.6.14 and shot checks ran separately. The nineteen previously successful controls from the original 21 have verification runs only. The sixteen new shuffles all have timings. [Primary data](search-budget.csv) · [Screened fallbacks](search-budget-fallbacks.csv)

| Seed | Method | 1 worker (ms) | 4 workers (ms) | Peak RSS (MiB) | Max absolute complex error |
|---:|---|---:|---:|---:|---:|
| 1209 | Compact → Blocks | 581.3 / 172.3 | 184.7 / 59.4 | 123.9 / 38.2 | 3.08e-10 / 7.25e-18 |
| 1210 | Compact → Blocks | 618.0 / 219.8 | 187.8 / 69.6 | 124.0 / 42.0 | 2.86e-10 / 5.36e-18 |
| 1301 | Compact | 663.8 / 680.2 | 195.8 / 200.0 | 131.0 / 131.1 | 4.21e-10 / 4.21e-10 |
| 1400 | Compact | 520.5 / 523.4 | 183.2 / 182.5 | 128.5 / 128.6 | 3.23e-10 / 3.23e-10 |
| 1417 | Compact | 578.9 / 585.0 | 194.4 / 199.2 | 117.4 / 117.5 | 4.04e-10 / 4.04e-10 |
| 1420 | Compact | 555.8 / 559.6 | 178.0 / 180.8 | 130.6 / 130.7 | 4.36e-10 / 4.36e-10 |
| 1421 | Compact | 639.2 / 645.8 | 198.1 / 200.5 | 123.7 / 123.8 | 5.09e-10 / 5.09e-10 |
| 1428 | Compact → Blocks | 619.0 / 334.3 | 184.0 / 145.5 | 103.7 / 59.5 | 3.21e-10 / 6.40e-18 |
| 1460 | Compact | 210.8 / 215.4 | 82.2 / 83.1 | 67.9 / 68.0 | 3.77e-10 / 3.77e-10 |
| 1463 | Compact → Blocks | 623.5 / 228.1 | 205.8 / 69.7 | 108.1 / 45.7 | 2.67e-10 / 8.88e-18 |

## Changing the queries

The two motivating circuits were also checked with smaller and larger batches at four workers. Clustered queries cover a shuffled aligned block of 256 addresses. Duplicates repeat sixteen scattered addresses sixteen times. Qulacs supplied the reference for the union of all requested addresses on each circuit. Within each batch every returned value was compared in request order. Each build was deterministic and all unchanged routes kept their previous bytes. Four alternating pairs per cell. [Batch samples](search-budget-batches.csv)

The 256-query clustered and duplicate batches were already affordable and retain their original orders. At 512 scattered addresses only seed 1209 switches. Both seeds fall back at 1,024 addresses, costing a further 8.7 and 5.4 ms respectively in this sample. Spending more time planning does have a cost on unsuccessful searches. The search allowance is deterministic and does not account for the speedup of multi-worker execution.

| Seed | Batch | Method | 4 workers (ms) | Peak RSS (MiB) | Max absolute complex error |
|---:|---|---|---:|---:|---:|
| 1209 | scattered-1 | Blocks | 3.5 / 3.5 | 12.4 / 12.6 | 2.45e-18 / 2.45e-18 |
| 1209 | scattered-32 | Blocks | 30.4 / 30.4 | 51.1 / 51.2 | 4.66e-18 / 4.66e-18 |
| 1209 | scattered-128 | Blocks | 62.5 / 62.7 | 52.0 / 51.2 | 6.65e-18 / 6.65e-18 |
| 1209 | scattered-256 | Compact → Blocks | 185.5 / 59.3 | 123.9 / 41.7 | 3.08e-10 / 7.25e-18 |
| 1209 | scattered-512 | Compact → Blocks | 189.0 / 91.0 | 124.0 / 45.8 | 3.08e-10 / 7.25e-18 |
| 1209 | scattered-1024 | Compact | 190.1 / 198.8 | 124.0 / 124.1 | 3.36e-10 / 3.36e-10 |
| 1209 | clustered-256 | Blocks | 9.9 / 9.8 | 24.5 / 24.6 | 4.61e-18 / 4.61e-18 |
| 1209 | duplicates-256 | Blocks | 14.2 / 14.2 | 40.8 / 42.2 | 3.22e-18 / 3.22e-18 |
| 1210 | scattered-1 | Blocks | 2.6 / 2.6 | 10.9 / 11.0 | 4.98e-19 / 4.98e-19 |
| 1210 | scattered-32 | Blocks | 37.3 / 37.3 | 52.2 / 47.3 | 5.65e-18 / 5.65e-18 |
| 1210 | scattered-128 | Blocks | 64.4 / 64.3 | 54.3 / 55.7 | 7.58e-18 / 7.58e-18 |
| 1210 | scattered-256 | Compact → Blocks | 188.2 / 69.0 | 124.0 / 41.6 | 2.86e-10 / 5.36e-18 |
| 1210 | scattered-512 | Compact | 195.5 / 195.9 | 124.1 / 124.1 | 2.94e-10 / 2.94e-10 |
| 1210 | scattered-1024 | Compact | 195.1 / 200.5 | 124.1 / 124.2 | 3.60e-10 / 3.60e-10 |
| 1210 | clustered-256 | Blocks | 67.7 / 67.7 | 46.0 / 42.8 | 1.31e-17 / 1.31e-17 |
| 1210 | duplicates-256 | Blocks | 22.8 / 23.0 | 49.7 / 49.8 | 5.65e-18 / 5.65e-18 |

## Verification and replay

For the 44 independently checked circuits the primary comparison covers 11,264 amplitudes against Qulacs. Where the method is unchanged the output matches byte for byte. All returned amplitudes match across worker counts within each build. After each lookup the authored circuit's grouped sampler reproduced 256 ordered shots at each of seeds 42, 159 and 1027, covering 33,792 shots per worker count. Four circuits changed numerical results through a switch to blocks. Their errors are in the table. There is no sampling code change.

404 native core tests passed, including the exact budget boundary, charging for prior orders, the minimum order count, stopping on an existing winner and a reduced cutoff. The differential test matched all 13,440 original order decisions. Clippy retained 18 existing warnings. The release WebAssembly build in Node 22.16.0 selected blocks at both motivating seeds with maximum errors of 6.81 × 10⁻¹⁸ and 6.96 × 10⁻¹⁸ against Qulacs. No browser deployment was performed.

Apply the [reverse patch](search-budget-baseline.patch) to a disposable copy for the twelve-order baseline. Follow the [worker build commands](output-boundary.md#verification-and-replay) there and in the candidate tree. To regenerate the traces, apply the [trace patch](search-budget-trace.patch) to a third copy of the candidate and build the same worker. The verification driver runs in the NumPy and Qulacs environment. Its full replay also times the nineteen previous controls. Use paths to the respective workers as arguments.

```sh
bench=docs/benchmarks/mixed-boundary
python "$bench/trace_search_budget.py" "$trace"
python "$bench/trace_search_budget.py" "$trace" 1400 1464 > /tmp/screen.csv
python "$bench/compare_search_budget.py" "$before" "$after"
python "$bench/compare_search_budget.py" "$before" "$after" /tmp/screen.csv
python "$bench/check_search_budget_batches.py" "$before" "$after"
python "$bench/check_output_boundary_web.py" 1209
python "$bench/check_output_boundary_web.py" 1210
```
