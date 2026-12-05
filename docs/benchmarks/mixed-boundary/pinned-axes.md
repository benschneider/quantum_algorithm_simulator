# Removing fixed binary indices from block contractions

December 5, 2026. The [previous comparison](projection-counts.md) sped up planning while retaining the selected orders. Six shuffles from the [earlier screens](search-budget.md) still required compact evolution at 256 scattered addresses. The final search now uses constraints visible in the compiled tensors. The [replay sequence](block-history.md) restores each earlier solver.

## Rule and accuracy

For a given output bit r, let a leaf A(r,x,i) depend on an internal binary edge x and other indices i. If every nonzero entry in each row r has the same x = b(r), the contraction with its neighbor B simplifies exactly.

```text
sum_x A(r,x,i) B(x,j) = A(r,b(r),i) B(b(r),j)
```

The [implementation](../../../crates/quantsim_core/src/core/compact/blocks/pin.rs) scans a leaf's support separately for each query row. Both rows must fix the edge independently of every other internal index. An empty row contributes zero for either choice. If both rows select the same bit, the neighbor can use a constant slice. If the selected bit depends on the row, the neighbor inherits the source's output bit. Each leaf can index at most one output bit, so a conflicting dependency prevents the reduction. An unmasked leaf is tested as a single row. No amplitudes are discarded by a threshold. Even the smallest nonzero f64 value participates in the support test.

After slicing both ends, a scalar source can be multiplied into its neighbor if that neighbor already indexes any output bit needed by the scalar. Both affected leaves are revisited. Each successful step removes one edge. Other endpoints keep their indices until empty leaves are removed at the end. The operation keeps complex phase and uses no complex conjugation. The identity is exact algebraically for the represented tensors. As with other block contractions, subsequent arithmetic uses complex f64 with floating-point rounding. The newly selected block calculations have different rounding from the earlier compact results.

The existing output scan handles gates with one input per output row. Internal index elimination can also exploit partial constraints in a tensor after local gates have been folded, and can continue through other leaves. The rule applies to the compiled leaf values without a gate-name or circuit-shape condition. In a pilot on the six earlier fallbacks, using the original three priorities on the constrained network admitted four. Absorbing all single-leg leaves without checking support admitted two. Restricting support checks to single-leg leaves also admitted two. The final pass cycles through all four existing priorities.

## Planning cost and limits

The [dispatcher](../../../crates/quantsim_core/src/core/compact/blocks.rs) preserves every successful original or output-mapped plan. A search failing entirely on structural limits keeps its existing fallback. When completed orders lose on cost, the new pass simplifies the mapped network if available, or the original otherwise. It searches only if at least one internal edge was removed. The previous plan cache and sampling are unchanged. The rank-20 limit, 32 MiB retained cache and 64 MiB live tensor limits apply to all passes. Each search has its own bounded projection counter. The initial and mapped leaf arrays can briefly coexist before the first is released. No numerical intermediate from a failed search is retained.

The [previous profile](projection-counts.md#profile) measured approximately 0.5–1 μs per leaf per order on the reference host. The planner now charges 1 μs. Halving the allowance for the first two passes to 2% along with the charge preserves their previous attempt counts and winners. Their twelve-order minimum and existing stopping rules are unchanged. The third pass has no minimum and a ceiling of 96. It counts every preceding order at its respective network size against 4% of the current estimated execution cost. The combined ceiling is 288 orders. An accepted plan can lower the cutoff enough to stop immediately. This estimate is a search heuristic. It excludes output mapping and support scans and is independent of worker count. An unsuccessful search can increase latency. [Per-pass trace](pinned-axes-trace.csv)

## Fallback results

The primary set comprises all six previous compact fallbacks among the earlier 44 verified circuits. A separate [screen of all 64 consecutive seeds 1500–1563](pinned-axes-screen.csv) was run after fixing the rule and priorities. It executes both builds and checks route and digest equality where the route is unchanged. Fifty-six already selected blocks. Three of the remaining eight switched to blocks. All eight fallbacks are included below. These circuits share the same randomized gate distribution. The fresh screen measures transfer within that distribution.

Each fixture has 22 qubits, 324 gates and 256 scattered queries. Time in milliseconds includes the public call through planning and evaluation. Peak RSS is the largest fresh-process high-water mark across four timing runs at four workers. Each cell gives before / after. Times are medians across four alternating pairs, Apple M1 Max, release Rust 1.99.1, local checkout based on d845f84. Parsing, serializing, Qulacs and shot verification are outside timing. [Raw timings and digests](pinned-axes.csv)

| Seed | Method | 1 worker (ms) | 4 workers (ms) | Peak RSS (MiB) | Maximum absolute complex error |
|---:|---|---:|---:|---:|---:|
| 1301 | Compact → Blocks | 669.4 / 214.8 | 207.1 / 66.1 | 131.0 / 37.7 | 4.21e-10 / 5.21e-18 |
| 1400 | Compact | 523.6 / 524.4 | 180.1 / 182.8 | 128.5 / 128.6 | 3.23e-10 / 3.23e-10 |
| 1417 | Compact → Blocks | 581.3 / 278.8 | 198.1 / 85.6 | 117.3 / 24.6 | 4.04e-10 / 9.28e-18 |
| 1420 | Compact → Blocks | 556.8 / 72.2 | 178.8 / 25.8 | 130.6 / 32.8 | 4.36e-10 / 6.61e-18 |
| 1421 | Compact → Blocks | 642.5 / 308.1 | 205.2 / 93.7 | 123.7 / 52.4 | 5.09e-10 / 9.51e-18 |
| 1460 | Compact → Blocks | 210.7 / 81.6 | 82.5 / 29.3 | 67.9 / 40.3 | 3.77e-10 / 8.49e-18 |
| 1505 | Compact → Blocks | 629.0 / 253.4 | 196.8 / 79.0 | 95.9 / 38.7 | 3.24e-10 / 4.39e-18 |
| 1513 | Compact | 360.4 / 361.2 | 134.0 / 137.0 | 60.4 / 60.5 | 3.57e-10 / 3.57e-10 |
| 1522 | Compact → Blocks | 410.5 / 153.3 | 142.7 / 78.2 | 131.5 / 65.8 | 2.44e-10 / 1.09e-17 |
| 1532 | Compact | 628.4 / 638.4 | 206.6 / 211.1 | 107.2 / 107.3 | 2.55e-10 / 2.55e-10 |
| 1535 | Compact | 485.6 / 488.6 | 160.6 / 166.7 | 130.3 / 130.4 | 2.50e-10 / 2.50e-10 |
| 1553 | Compact | 637.2 / 639.6 | 199.1 / 210.9 | 130.2 / 130.4 | 3.04e-10 / 3.04e-10 |
| 1559 | Compact | 443.4 / 445.9 | 157.8 / 161.6 | 131.3 / 131.4 | 4.09e-10 / 4.09e-10 |
| 1563 | Compact → Blocks | 694.8 / 380.7 | 216.2 / 119.2 | 127.9 / 57.1 | 5.60e-10 / 9.55e-18 |

Five of six previous fallbacks and three of eight fresh fallbacks switch to blocks. The eight improvements range from 1.81× to 6.93× at four workers. The remaining six show additional time ranging from 2.7 to 11.8 ms. Peak memory decreases on all eight promotions.

## Query distribution

Four alternating fresh-process pairs per cell, four workers. Seeds 1209 and 1210 exercise the previous improvements, and 1420 and 1460 exercise the new constraints. The full sweep covers 1, 32, 128, 256, 512, 1,024 and 4,096 scattered queries, 256 clustered queries, and 256 queries repeating sixteen addresses. The table shows all previously compact batches. The other batches retained their previous method and bytes. Qulacs was run independently for the complete set of queried addresses per circuit. [Batch timings and errors](pinned-axes-batches.csv)

| Seed | Batch | Method | Time (ms) | Peak RSS (MiB) | Maximum absolute complex error |
|---:|---|---|---:|---:|---:|
| 1209 | scattered-1024 | Compact | 199.7 / 203.4 | 124.0 / 124.1 | 3.36e-10 / 3.36e-10 |
| 1209 | scattered-4096 | Compact | 209.5 / 210.2 | 124.3 / 124.3 | 5.23e-10 / 5.23e-10 |
| 1210 | scattered-512 | Compact → Blocks | 201.7 / 90.1 | 124.0 / 54.2 | 2.94e-10 / 6.53e-18 |
| 1210 | scattered-1024 | Compact | 193.9 / 202.4 | 124.2 / 124.2 | 3.60e-10 / 3.60e-10 |
| 1210 | scattered-4096 | Compact | 201.2 / 208.9 | 124.3 / 124.4 | 4.26e-10 / 4.26e-10 |
| 1420 | scattered-256 | Compact → Blocks | 175.6 / 26.0 | 130.6 / 33.0 | 4.36e-10 / 6.61e-18 |
| 1420 | scattered-512 | Compact → Blocks | 175.8 / 40.8 | 130.5 / 39.7 | 4.41e-10 / 6.61e-18 |
| 1420 | scattered-1024 | Compact → Blocks | 177.7 / 63.4 | 130.7 / 33.2 | 5.15e-10 / 9.12e-18 |
| 1420 | scattered-4096 | Compact | 180.8 / 196.5 | 130.8 / 130.9 | 5.78e-10 / 5.78e-10 |
| 1460 | scattered-128 | Compact → Blocks | 82.6 / 25.1 | 67.9 / 34.8 | 3.77e-10 / 8.49e-18 |
| 1460 | scattered-256 | Compact → Blocks | 82.6 / 29.4 | 67.9 / 40.6 | 3.77e-10 / 8.49e-18 |
| 1460 | scattered-512 | Compact → Blocks | 82.7 / 41.2 | 67.9 / 44.2 | 5.86e-10 / 1.26e-17 |
| 1460 | scattered-1024 | Compact | 83.3 / 87.7 | 68.1 / 68.2 | 5.86e-10 / 5.86e-10 |
| 1460 | scattered-4096 | Compact | 85.1 / 90.3 | 68.4 / 68.5 | 6.56e-10 / 6.56e-10 |

Seed 1420 benefits through 1,024 scattered addresses. All four cases use compact evolution at 4,096 addresses, with an additional 0.7–15.7 ms in these measurements.

A [phase control](pinned-axes-phases.csv) replayed the 32 cases from the [earlier phase sweep](../dense-crossover/order-search.md#phase-queries) with four workers, five calls per case. The immediate baseline and candidate agreed on every method and output digest. The 16-wire detach fixture already selected blocks in the immediate baseline. The older phase sweep recorded projected phase for that fixture.

## Verification and replay

All fourteen previously compact cases received fresh Qulacs checks at 256 addresses. The eight promotions have maximum absolute complex errors below 1.1 × 10⁻¹⁷. The other six retain their previous amplitude bytes. The remaining 38 circuits in the earlier 44-case suite reproduced their [saved block digests](pinned-axes-digests.csv) at one and four workers. Across these 52 circuits the 39,936 seeded shots per worker count matched their respective references. The eight fresh fallbacks and all six earlier fallbacks were compared to the immediate baseline. The 38 controls matched the saved samples. The other 56 fresh shuffles received four-worker method and digest comparisons in the screen. Those 56 were outside the shot and independent Qulacs comparisons.

410 native core tests passed. New tests include propagation with an inverted bit at position 127, complex phase, independent output bits, a zero row, the smallest positive f64 coefficient, and explicit internal-edge sums on 256 sparse networks at eight addresses each. The final pass budget test checks the exact boundary and lack of a minimum. Separate checks of the existing order function matched the original 13,440 and 17,920 attempts. Clippy retained 18 previous warnings. The WebAssembly release build in Node 22.16.0 chose blocks for seeds 1420 and 1505, with maximum Qulacs errors of 7.23 × 10⁻¹⁸ and 3.73 × 10⁻¹⁸. The browser was not deployed.

Apply the [reverse patch](pinned-axes-baseline.patch) to a disposable copy to recreate the baseline. Build the native worker in each tree following the [build instructions](output-boundary.md#verification-and-replay). For the trace apply the [instrumentation patch](pinned-axes-trace.patch) to a separate candidate copy and build its worker. Use the NumPy and Qulacs environment for the independent comparisons.

```sh
bench=docs/benchmarks/mixed-boundary
python "$bench/screen_pinned_axes.py" "$before" "$after" > /tmp/screen.csv
python "$bench/compare_pinned_axes.py" "$before" "$after" /tmp/screen.csv
RAYON_NUM_THREADS=4 python "$bench/trace_pinned_axes.py" "$trace" /tmp/screen.csv
python "$bench/check_projection_digests.py" "$after" --blocks-only
python "$bench/check_search_budget_batches.py" "$before" "$after" --wide --seeds 1209 1210 1420 1460
python "$bench/check_output_boundary_web.py" 1420
python "$bench/check_output_boundary_web.py" 1505
```
