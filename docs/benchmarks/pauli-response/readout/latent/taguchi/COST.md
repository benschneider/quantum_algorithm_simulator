# Predicting the cost of a sampling strategy

2026-12-05. The [Taguchi lookup study](SAMPLING.md) found that a policy based on shot count missed some opportunities. Here the worker estimates the one-time preparation cost and the cost of one draw for each feasible strategy. The choice minimizes their sum after multiplying the draw cost by the requested number of shots. For two strategies with setup times A and B and draw costs a and b, equality occurs at (B−A)/(a−b) shots when the denominator is nonzero. A negative crossover means one strategy dominates for all nonnegative counts. The relevant crossover depends on how many factors each option can combine and how expensive its tables are.

## Structural inputs

The new opt-in `ParitySampler::lookup_costs` lists direct sampling, grouped alias widths 3, 5 and 8, and whole-output combination if feasible. It reports the number of factors and noise patterns absorbed by the tables, alias entries and tables, remaining scalar factors and their total number of bits, remaining noise flips, convolution work and exact retained lookup payload. The combined option uses the same coordinate planner as table construction. The grouped estimate simulates packing including factors left scalar by a limited budget. The method requires a fresh sampler and consumes no random numbers. Call `with_sampling_lookup` with the reported work and group width and the same byte allowance to prepare the selected option. The core contains no fitted timing coefficients. The benchmark implements the selection policy in Rust. It charges for the decision, including coordinate planning even if a combined lookup is not chosen. Selecting the combined option repeats that planning during construction.

Preparation uses a nonnegative linear model in packed sources, alias entries, alias tables, convolution work and packed sources in the combined path. Cost per draw uses an intercept, alias tables, scalar factors, scalar bits in excess of one per scalar factor, and scalar flips. Fit both with nonnegative least squares, weighting residuals by reciprocal measured time with a floor of 500 ns for preparation and 10 ns per draw. This roughly balances relative errors while avoiding extreme weights on very short timings. All coefficients in [the fitted model](cost_weights.csv) have units of nanoseconds per counted operation. They are machine- and implementation-dependent. The features describe work for single-word outputs and ignore probability-dependent branches and cache effects. The coefficients are frozen before confirmation.

## Taguchi workloads

[Run matrix](cost_matrix.csv) uses the same outer L9 structure as the preceding study, with three seeds in each phase and two memory allowances. The [screen](cost_screen.csv) covers 16, 48 and 128 wires, ranks 6, 10 and 14, counts 32, 512 and 8,192, three structures (repeated, scattered and pairs), and 4 KiB or 1 MiB. The [confirmation](cost_confirm.csv) uses 24, 72 and 144 wires, ranks 7, 11 and 15, counts 96, 1,536 and 24,576, and 16 KiB or 1 MiB. All confirmation widths, ranks, counts and seeds are unseen during training. The structures and 1% readout noise model are shared. Confirmation adds the shifted L9 of workload combinations. Each cell evaluates all feasible strategies. This is a cost-model follow-up with Taguchi workload arrays, using the structural features of the actual strategies rather than fitting categorical control effects.

Each of 54 training and 108 confirmation cells runs in a fresh release worker with one compiled circuit plan. Methods rotate and alternate order over nine passes, discarding two warmups. Each timed run creates a fresh seeded sampler, optionally estimates costs, builds the chosen lookup and draws with a digest. The worker reports separate source preparation, decision, lookup preparation and sampling times. Measurements use an M1 Max with one numerical thread. Shared process RSS includes all methods in a cell and cannot be used for per-method memory comparisons. Payload is the exact retained alias storage excluding construction scratch and allocation overhead. A repeated run has warmer caches than the previous study's fresh process per measurement.

## Confirmation

[Per-case results](cost_results.csv) use median source preparation + decision + lookup preparation + draws. The baseline is grouped width eight at the same memory limit. The previous policy uses the nearest shot category in log space, scaling its work allowance by the actual shot count. It is scored offline using the corresponding fixed method's time, with no charge for selecting or checking combination feasibility. The fastest measured fixed method is an optimistic reference. The new selector is timed in the worker and the same method is separately measured as a fixed choice. Ratios including planning add the shared build measurement. A ratio below one is faster than grouped.

| Policy | RMS ratio | Worst ratio | Geometric mean with planning | Median decision µs | Max payload KiB |
|---|---:|---:|---:|---:|---:|
| Grouped | 1.000 | 1.000 | 1.000 | 0.00 | 82.9 |
| Shot categories, offline | 1.021 | 1.714 | 0.616 | 0.04 | 82.9 |
| Cost choice, offline | 0.621 | 1.000 | 0.518 | 0.00 | 576.0 |
| Fastest fixed per cell | 0.621 | 1.000 | 0.518 | 0.00 | 576.0 |
| Cost choice, timed | 0.658 | 1.036 | 0.528 | 4.19 | 576.0 |

The cost model chose the fastest fixed method by measured cell median in all 108 cells. It chose combined lookup 54 times, five-bit groups 39 times and eight-bit groups 15 times. The timed selector beat grouped in 97 cells. The remaining overhead matters most when the model chooses the baseline itself. The worst ratio of 1.036 occurred on a 72-wire repeated rank-15 workload at 1,536 shots with a 1 MiB allowance. The selector chose the original eight-bit groups and spent 7.58 µs making the decision. With a 16 KiB allowance the RMS ratio is 0.585 and with 1 MiB it is 0.724, each against grouped at the same allowance. These ratios have different denominators.

The largest chosen table uses 576 KiB for 32,768 combined outcomes. The model optimizes time subject to the byte ceiling. It does not minimize memory within that ceiling. The three counts are widely spaced, and each outer array contains only nine structural combinations. Three seeds vary angles and masks within these structures. The perfect method-ranking result is specific to this grid. A more stringent test would target the predicted crossover counts and scenarios with several output words, larger factors or different noise rates. Reusing a structural plan for several parameter vectors could amortize the decision.

## Checks and reproduction

Every estimated lookup payload matches the actual bytes after construction, with no allowance violations. Each selected strategy has the same digest as its fixed counterpart in all timed runs. Native and WebAssembly tests check the exact combined state and work boundaries, grouped payload under partial budgets, multiword outputs and no random consumption. The 36 previous seeded checks and 18 Qulacs histograms were rerun after refactoring the combined planner. Existing lookup methods and automatic dispatch are unchanged. The selected strategy may give a different seeded sequence from another strategy.

Use the [worker build](../../reference/README.md#reproduce) and the Qulacs environment with SciPy.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
f="$p/taguchi_cost.py"
"$QPY" "$f" design
"$QPY" "$f" screen "$d/worker"
"$QPY" "$f" train
"$QPY" "$f" confirm "$d/worker"
"$QPY" "$f" assess
```

The [targeted crossover study](CROSS.md) tests the frozen coefficients near ties and reduces decision overhead.
