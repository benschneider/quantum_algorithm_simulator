# Planning block contractions and reusing unsuccessful searches

December 5, 2026. The [real-row comparison](real-rows.md) isolated 22 ms of planning before a 0.18 ms projected lookup. Simply bypassing blocks would have changed the precision of successful calculations. This change preserves the search and its successful orders.

The [subsequent output mapping](../mixed-boundary/output-boundary.md) addresses the shuffled fallback in the mixed sweep. Use the [patch sequence](../mixed-boundary/block-history.md) to restore this experiment from the current checkout.

## First lookup

The [trace](order-search-trace.csv) shows that the 22-wire cancelled star with 128 seeded phases has 192 leaves. The original budget admits 75 deterministic orders. All 75 exceed rank 20 after 170–180 merges. At 20 wires all 19 orders exceed the rank limit. At 16 wires ten orders exceed the rank limit and two exceed the 64 MiB live payload limit. Each measurement describes this planner's finite search. Other contraction orders could still be feasible.

The [planner](../../../crates/quantsim_core/src/core/compact/blocks/plan.rs) builds the initial network once. Each edge has exactly two endpoints. Their XOR lets either endpoint identify the other. At a merge, axes between the two inputs are retired. For each remaining axis, replace the endpoint in the merged pair with the new node ID. Walking the left axes and then the right axes preserves the original output order. The sorted neighbor IDs give shared-edge counts and the same sequence of candidate insertions and seeded tie breakers as the previous ordered sets. Initial candidates retain their first-encounter order. Disconnected scalar roots still merge in their original order.

The initial graph validates that every edge occurs twice on different leaves. The compiler creates at most two new edges per leaf, so 16-bit edge and tensor indices cover the 1,024-leaf limit. The queue priority and work exponent fit in eight bits under the rank-20 and 4,096-query limits. The inline axis list fits every admitted intermediate. The output rank follows from the queue's work exponent w and input ranks a and b as 2w−a−b, enabling early rejection before constructing an output. The final merge-axis vectors are populated only when an order beats the incumbent. Scoring, projection probes and their remaining budget, cache selection and contraction arithmetic retain their previous order. The [pilot with endpoint tracking alone](order-search-topology.csv) isolates the first improvement.

## Repeated lookup

A [single record per calling thread](../../../crates/quantsim_core/src/core/compact/blocks/plan/failure.rs) remembers the last layout whose attempted orders all failed structurally. The search is deterministic for an ordered list of leaf axes, leaf masks and the ceiling of log₂(batch length). These inputs determine the priorities and tie breakers. Actual addresses affect projected-key counts and cost scoring, which never change a merge choice within an order. An order rejected before completion cannot update the incumbent. The initial budget therefore determines how many failed attempts are needed. A repeat matches the full lists exactly and requires no more attempts than the record covers. A larger search, changed connections or different batch bit count triggers a fresh search. If any attempted order completed, its cost could vary with the query and the failure is never stored.

The record stores no input amplitudes, angles or query values. It retains at most 1,024 masks, 1,024 length fields and 4,096 axis occurrences, a maximum of 26 KiB of array payload per calling thread. A new structural failure replaces the previous record. A successful search leaves the record intact. Plans on other threads are independent. There is no lock or public API change. Each query still builds the circuit's leaf tensors from current parameters, validates its addresses and executes the selected solver. No old numerical result is returned.

## Phase queries

Four paired rounds at one, four and eight configured workers, 64 evenly spaced addresses in the displayed rows. Median first and warm milliseconds before / after at four workers. Each process performs one first call and four warm calls. The warm column aggregates the four per-process medians. Peak MiB is maximum process RSS over the four timing runs. Calls include validation, planning and execution, excluding fixture construction and serialization. Apple M1 Max, release Rust 1.99.1, local checkout based on d845f84. [All 32 cases and output digests](order-search-final.csv) · [Fixture details](real-rows.md#public-batch-comparison)

| Wires | Case | Method | First ms | Warm ms | Peak MiB |
|---:|---|---|---:|---:|---:|
| 16 | real-tail | ProjectedPhase | 3.552 / 1.600 | 3.387 / 0.162 | 3.73 / 3.47 |
| 20 | real-tail | ProjectedPhase | 5.640 / 2.455 | 5.448 / 0.200 | 3.92 / 3.59 |
| 22 | unequal | Blocks | 0.907 / 0.574 | 0.722 / 0.435 | 3.64 / 3.47 |
| 22 | real-forward | Blocks | 1.039 / 0.674 | 0.855 / 0.526 | 3.69 / 3.56 |
| 22 | real-chain | Compact | 0.108 / 0.105 | 0.062 / 0.062 | 2.78 / 2.67 |
| 22 | real-tree | Blocks | 0.886 / 0.547 | 0.701 / 0.410 | 3.61 / 3.48 |
| 22 | real-shuffle | Blocks | 0.899 / 0.543 | 0.707 / 0.403 | 3.59 / 3.45 |
| 22 | real-triple | ProjectedPhase | 0.151 / 0.147 | 0.086 / 0.089 | 3.16 / 3.05 |
| 22 | real-tail | ProjectedPhase | 21.592 / 8.728 | 21.364 / 0.222 | 3.94 / 3.70 |
| 22 | tilted | ProjectedPhase | 0.073 / 0.069 | 0.042 / 0.042 | 2.73 / 2.66 |

The 22-wire phase tail improves about 2.5× on the first call and 96× when the search record applies. The plain unequal star retains its higher-precision block contraction, with a warm time of 0.435 ms. The triple skips block planning during network compilation and its timing changes little.

## Changing inputs

A [ten-query sequence](vary_phase.rs) constructs a new 22-wire circuit before each call on the same thread. The angle step changes the final phase, addresses changes every address, shorter requests 33 values, plain removes the phase tail, restored returns to the original, changed adds a new edge, back restores the old graph, more requests 65 values and again repeats that batch. Each variation starts from the original fixture. The build order alternates across six fresh-process rounds. The outputs are compared byte for byte, including explicit checks that the changed inputs produce different results. Median milliseconds before / after, four workers. [Raw results](order-search-vary.csv)

| Step | Method | Time ms |
|---|---|---:|
| first | ProjectedPhase | 22.444 / 9.091 |
| angle | ProjectedPhase | 22.159 / 0.260 |
| addresses | ProjectedPhase | 21.645 / 0.255 |
| shorter | ProjectedPhase | 21.473 / 0.248 |
| plain | Blocks | 0.809 / 0.536 |
| restored | ProjectedPhase | 21.576 / 0.255 |
| changed | ProjectedPhase | 21.664 / 9.068 |
| back | ProjectedPhase | 21.690 / 8.781 |
| more | ProjectedPhase | 21.551 / 8.728 |
| again | ProjectedPhase | 21.377 / 0.249 |

The 33- and 64-query searches have the same batch bit count. Changing to 65 requires a new search. The successful plain block plan leaves the previous negative record available. Changing the graph replaces it after the new graph fails, so returning to the original graph incurs a fresh search.

## Fresh mixed circuits

Nine 22-wire, 324-gate circuits and 256 scattered addresses. Original, layered and shuffled fixtures use the [existing generators](../mixed-boundary/random_block_scaling.py). Each timed run is a fresh process with no prior search record. Medians across four paired rounds in alternating order. Peak MiB is maximum process RSS for four workers. The timing interval covers the complete public batch call. Qulacs 0.6.14 supplies an independent complex128 reference. The error column is the largest absolute complex difference across the 256 addresses. All routes and output bytes matched the previous build. [Trials and digests](order-search-mixed.csv)

| Layout | Seed | Method | 1 worker ms | 4 workers ms | Peak MiB | Qulacs error |
|---|---:|---|---:|---:|---:|---:|
| original | 53 | Blocks | 42.627 / 41.212 | 14.193 / 12.892 | 37.42 / 37.25 | 5.36e-18 |
| original | 197 | Blocks | 142.632 / 138.063 | 45.676 / 40.800 | 35.52 / 34.28 | 4.24e-18 |
| original | 311 | Blocks | 153.029 / 148.751 | 55.238 / 50.241 | 24.23 / 21.22 | 4.40e-18 |
| layers | 701 | Blocks | 91.925 / 88.386 | 29.756 / 26.545 | 32.59 / 33.36 | 5.45e-18 |
| layers | 809 | Blocks | 52.724 / 51.132 | 17.494 / 15.789 | 37.59 / 37.22 | 7.52e-18 |
| layers | 997 | Blocks | 25.332 / 24.477 | 25.317 / 24.540 | 26.38 / 26.23 | 1.07e-17 |
| shuffled | 701 | Compact | 671.977 / 666.839 | 204.228 / 196.178 | 97.47 / 97.17 | 9.66e-10 |
| shuffled | 809 | Blocks | 86.743 / 83.928 | 31.959 / 28.867 | 43.66 / 44.55 | 5.42e-18 |
| shuffled | 997 | Blocks | 101.545 / 97.836 | 36.869 / 34.026 | 45.56 / 45.12 | 5.78e-18 |

All eight previously successful block cases improve in the four-worker sample. The shuffled seed 701 still uses compact evolution and takes 196 ms. This is the largest remaining runtime and accuracy gap in this set. The search record leaves that first-call decision unchanged.

## WebAssembly

Node 22.16.0, 64 addresses, eight alternating rounds following 24 warmups. Median milliseconds before / after including construction and serialization. Each build has its own instance and its own record. All returned bytes matched. Browser interaction and deployment were outside the test. [Raw samples](order-search-web.csv)

| Case | 16 wires | 20 wires |
|---|---:|---:|
| tilted | 0.124 / 0.120 | 0.086 / 0.085 |
| unequal | 0.792 / 0.510 | 0.926 / 0.555 |
| real-forward | 0.844 / 0.511 | 1.055 / 0.634 |
| real-chain | 0.117 / 0.111 | 0.106 / 0.101 |
| real-tree | 0.717 / 0.408 | 0.890 / 0.495 |
| real-shuffle | 0.714 / 0.403 | 0.895 / 0.488 |
| real-mixed | 0.734 / 0.428 | 0.909 / 0.532 |
| real-triple | 0.079 / 0.077 | 0.106 / 0.104 |
| real-tail | 4.236 / 0.255 | 6.792 / 0.303 |

## Verification and replay

401 native core tests passed. New tests cover parallel edges, malformed networks, disconnected components, changed masks, edge order, batch size, search budget and a completed order that loses on cost. A [differential check](../mixed-boundary/check_order_equivalence.rs) compared the old and new order functions for 13,440 attempts across 35 generated networks and four batch sizes, with 96 seeded priorities per case. It forced early projection-budget exhaustion in some cases. All 9,992 completed orders matched score bits, peak, child IDs, axes, masks and cache modes. The other 3,448 orders failed in both. The projection count maps and remaining probe budgets matched after every attempt. This check shares the unchanged projection counter and scoring types.

The mixed sweep compared 2,304 complex outputs to Qulacs and checked 6,912 seeded shots against the previous build at each worker count, using 256 shots at seeds 42, 159 and 1027 per circuit. The phase sweep checked all returned amplitude bytes. Clippy retained 18 previous warnings. The change is limited to selected-amplitude block planning. No sampling routine or chemistry code changed.

Apply the [baseline patch](order-search-baseline.patch) to a separate copy. Follow [the phase replay](real-rows.md#verification-and-replay) with `--real` for compare_projected_phase.py and compare_phase_query_web.cjs. For the trace, apply the [instrumentation patch](order-search-trace.patch) to that baseline copy and run phase_query.rs with arguments `22 real-tail --query-only 64`, repeating at 16 and 20 wires. It prints per-attempt diagnostics on stderr. For the variation test build vary_phase.rs in both trees and pass both binaries to compare_vary_phase.py. For the mixed test build native_block_lookup.rs from mixed-boundary in both trees and pass the binaries to [compare_order_search.py](../mixed-boundary/compare_order_search.py) in the Qulacs environment. For the per-order differential test pass the baseline plan.rs to [check_order_equivalence.py](../mixed-boundary/check_order_equivalence.py) from the candidate checkout. It builds an isolated core with the old order function as a test module.
