# Does the frozen setup estimate transfer to WebAssembly?

5 December 2026 · Follow-up to the [native Taguchi map](MAP.md) at 001b978. We kept all ten [native coefficients](cost_weights.csv) and the 1.25 multiplier fixed. No Wasm timing was used to choose a coefficient or a shot count. The production selector is unchanged.

## Matched design

Reuse the 36 workload/seed/noise combinations from the native transfer L9. They cover 48, 96 or 144 wires, rank 9, 12 or 14, one to three output words, repeated, scattered or paired contributions, two seeds and two flip rates. They are held out from the original fit and reused across targets. The test isolates a change of execution environment on the same machine. The L9 does not resolve all interactions.

Cross each workload with 16 KiB, 128 KiB and 1 MiB of retained lookup payload. These limits apply to tables. They do not cap the process or the Wasm heap. At each budget, a one-shot probe returns feasible alternatives and structural counts. If a combined table fits, find the shot count at which its unadjusted predicted cost first beats all four alternatives at that budget. Measure at 0.6, 1.1, 1.4 and 2 times that count, rounded to whole shots. If it cannot fit, use the native 1 MiB shot grid for a control. Eight shot counts differ from the native grid, all at 16 KiB. The 1 MiB grid exactly matches the native transfer. The four points per workload are dependent. We call 1.1× the near-switch slice. It targets the predicted switch and is not an estimate of the exact measured intersection.

The [matrix](wasm_matrix.csv) contains 432 cells. A combined table fits in 8, 20 and 36 of the 36 workloads respectively, giving 256 eligible cells and 176 controls. Smaller budgets select for smaller ranks. Compare the common eligible workloads before attributing any change to budget alone.

## Timing and verification

Rust 1.99.1 release core for wasm32-unknown-unknown, Node 22.16.0, V8 12.4.254.21-node.26 on Apple M1 Max, macOS arm64. The [Rust adapter](../../map_wasm.rs) runs the [native benchmark loop](../../worker_cost.rs) and imports a monotonic performance clock from [Node](../../map_wasm.mjs). Both selectors and all feasible fixed methods are measured inside one module. We use --no-liftoff to target optimized Wasm, one instance per randomized process block, an initial untimed workload and two warmups per method per cell. Each process measures seven repetitions with rotating method order. Three independent blocks give 21 repetitions per method and cell. The intervals include source construction, decision, lookup preparation, draws and digest accumulation, with clock calls at phase boundaries. Compilation, circuit parsing, layout construction, serialization and process startup are excluded. This measures warmed Wasm in V8. Browser startup, UI interaction, other engines and peak RSS were not measured.

The [report](../../taguchi_wasm_report.py) verifies the frozen choice formula, budget compliance, seeded digest and retained payload against the chosen fixed method at every repetition. At 1 MiB it also compares all 720 fixed-method digests with the archived native runs. Different methods may generate distinct streams. The same-method digest comparison is a regression check. It does not independently validate the distribution. The [compressed timings](wasm_raw.csv.gz), [cell medians](wasm_cells.csv) and [block summaries](wasm_summary.csv) distinguish pooled results from the three block estimates.

## Results

The correction transfers to larger eligible tables. All 64 changes of choice occur at 1.1× the original predicted crossover. At the other three shot levels and in all 176 ineligible cells both policies choose the same method. The table uses paired time reductions, computed as one minus the geometric mean of adjusted/original time using the pooled cell medians. A negative value means an increase. A miss means more than 10% slower than the fastest feasible fixed method in the same cell, including decision time. The range spans three process blocks and is not a confidence interval.

| Lookup budget | Near-switch eligible | Adjusted faster | Time reduction | Block range | Misses, original → adjusted | Sum of near-switch medians, original → adjusted |
|---|---:|---:|---:|---:|---:|---:|
| 16 KiB | 8 | 4 | −0.02% | −2.20% to +1.19% | 0 → 0 | 0.634 → 0.634 ms |
| 128 KiB | 20 | 15 | 3.74% | 2.62% to 3.91% | 3 → 0 | 6.282 → 5.834 ms |
| 1 MiB | 36 | 28 | 5.28% | 5.18% to 6.30% | 13 → 1 | 36.148 → 33.098 ms |

At 1 MiB the sum of near-switch medians fell 8.44%, compared with 9.26% in the native transfer on the same cells. This weights long jobs more heavily than the paired geometric mean. Across all 144 cells at 1 MiB, the sum fell from 131.03 to 128.58 ms (1.87%). The 95th percentile excess over the best fixed method fell from about 13.0% to 5.1%. The remaining miss was a 143-shot, rank-nine paired workload with 144 wires, three words, seed 582 and 2% flips. The adjusted selector chose the fastest fixed method but took 13.0% longer end to end, including 7.08 µs median decision time. The original policy was 7.3% above the fixed reference there. Comparing with the smallest measured median can favor the reference through timing noise.

**Which workloads benefit?** At 1 MiB the near-switch time reductions by rank were −0.13%, 6.77% and 8.98% for ranks 9, 12 and 14 respectively, with twelve workloads per rank. The adjusted policy won all twelve rank-14 cases. The eight common workloads that fit at every budget are rank nine. Their corresponding reductions across budgets were −0.02%, +0.84% and −0.12%. A larger budget admits additional layouts that benefit. Increasing the budget alone gives little gain for those common workloads. At 128 KiB all eight eligible rank-12 cases improved. The limited L9 cannot establish a rank threshold for arbitrary circuits.

**Why can a native coefficient help?** For rank 14 at 1 MiB, the median extra setup time of the combined table over its predicted alternative was 1.64× the predicted difference. Its median draw-time saving was 1.31× the predicted saving. Their relative inflation is about 1.25. For rank nine the corresponding factors were 1.53 and 1.37, much closer to each other. These are descriptive ratios of component medians near the switch. The correction scales combined setup alone, so the ratios explain the direction without implying an exact fitted crossover. The absolute native nanosecond estimates do not transfer directly. Leave the production policy unchanged. A browser engine on a different device would test transfer beyond this single V8 host.

All 720 matched native fixed-method digests agreed at 1 MiB. Both policies matched the digest and payload of their respective fixed choices at every budget, repetition and process block. All 27 portable linear-parity assertions passed under Node, including seeded fallback and lookup limits. The native benchmark worker rebuilt successfully with the conditional clock import.

![Measured time over the fastest fixed method at three lookup budgets](wasm_map.png)

## Reproduce

Run from the readout directory, with the native map data present. Use the same Python environment as [MAP.md](MAP.md), Node and the installed Rust Wasm target. The first two commands build the adapter and regenerate timings. The last three recreate the summaries and figure and run the portable core assertions. Raw files are replaced on rerun. The release worker is disposable.

```sh
out=$(mktemp -d)
python build_map_wasm.py "$out/map.wasm"
python taguchi_map_wasm.py "$out/map.wasm"
python taguchi_wasm_report.py
python taguchi_wasm_plot.py
python ../../maxcut/check_wasm.py linear_parity
```

[First and repeated calls in Chrome and Safari](BROWSERS.md) test the same frozen estimate.
