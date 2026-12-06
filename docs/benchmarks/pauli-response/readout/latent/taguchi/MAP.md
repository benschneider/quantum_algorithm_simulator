# Where does building one sampling table pay off?

5 December 2026 · Native release benchmark based on f3b567e. The [previous crossover study](CROSS.md) found a 38.5% loss on one repeated-mask workload. We tested whether the same estimation error occurs elsewhere. The production sampler and its defaults are unchanged.

## Separate the factors

We used a [Taguchi-style inner and outer design](https://www.itl.nist.gov/div898/handbook/pri/section5/pri56.htm). The inner layouts have four two-level factors. A is the number of wires (72 or 120), B the number of independent output bits (rank 10 or 13), C the packed output size (one or two 64-bit words), and D the contribution pattern (scattered or repeated masks). In binary coding the first eight rows use D = A XOR B XOR C. The complementary eight flip D alone. Each fraction balances pairs, but two-factor effects can be aliased within one fraction. Together they cover all sixteen combinations. We ran both fractions interleaved. This deliberately spends the extra eight rows to distinguish interactions.

The outer conditions are readout flips of 0 or 4% and four seeds. Seeds 541–542 form the screen and 561–562 check the same layouts with new parameters and masks. Each combination is tested at 0.8, 1 and 1.25 times the predicted shot count where combining everything first beats all four alternatives. We compute this count from structural features and the [frozen weights](cost_weights.csv), ignoring measured times. The allowance is 1 MiB. There are 128 workload/seed/noise combinations and 384 shot cells. Shot levels within a workload are dependent. These are deliberately difficult cases near a transition.

The [matrix](map_matrix.csv), [raw runs](map_raw.csv.gz) and [medians](map_cells.csv) contain all five fixed options and the existing experimental selector. One process per cell, two warmups and seven measured repetitions in rotating order. Total time includes creating the sampler from a compiled layout, choosing a strategy, preparing its lookup and drawing shots with a digest. Layout compilation and process startup are excluded. We compare each median with the smallest median among the fixed options. Taking the smallest measured time can favor the reference through timing noise. Each strategy is checked against its own seeded digest and payload across repetitions. The verifier checks that the selector agrees with its fixed choice. Different choices can consume different random numbers.

## What changed the crossover?

At the original predicted switch, the combined table was consistently expensive to prepare. The geometric mean of measured/predicted setup on the 64 screen center cells was 1.2503. On the held-out seeds the strongest main effect on that ratio was rank. Moving from rank 10 to 13 multiplied the ratio by 1.144, averaged over the other factors. Changing from scattered to repeated masks multiplied it by 0.959. The original repeated case exposed a more general bias. These are relative errors against a fitted setup estimate. They do not establish that repeated masks are intrinsically cheap. The [contrast table](map_effects.csv) gives all five main effects and ten pair interactions on log ratios at the predicted switch. A contrast is the geometric mean for positive coding divided by that for negative coding. For an interaction the coding is the product of the two signs. The script checks orthogonality. Interactions are descriptive and the seed count is small. The shot counts track each workload's own transition.

We tested a single multiplier on combined preparation. Its value comes from the screen alone. Draw estimates, the four alternatives and memory checks stay fixed. In offline replay on 192 held-out cells, the number of fixed choices more than 10% slower than the fastest fell from 47 to 4. The 95th percentile of the fixed-choice ratio fell from 1.329 to 1.055. These replay figures omit decision time. A separate timing test follows.

## Transfer to new layouts

Freeze the multiplier at 1.25. A fresh L9 uses 48, 96 or 144 wires, rank 9, 12 or 14, one to three words and repeated, scattered or paired contributions. Seeds 581–582, flips of 0 or 2% and shot multiples 0.6, 1.1, 1.4 and 2 of the original switch give 144 cells. The extremes check whether delaying the switch hurts away from the original decision boundary. This fraction tests transfer and does not isolate every interaction. Each cell has two fresh process blocks with randomized cell order and seven measured repetitions after two warmups per block. Within each process both selectors and all five alternatives rotate. The [worker](../../worker_cost.rs) accepts an optional eleventh coefficient for this comparison. The core gets no fitted coefficient. Use the median of fourteen totals per method per cell. [Matrix](map_transfer_matrix.csv) · [Raw timings](map_transfer_raw.csv.gz) · [Cell summaries](map_transfer_cells.csv).

| Time over the fastest fixed method, including selection | Original estimate | Adjusted estimate |
|---|---:|---:|
| Geometric mean excess | 2.64% | 1.05% |
| 95th percentile excess | 14.57% | 4.67% |
| Largest excess | 21.22% | 7.96% |
| Cells above 10% excess | 15 / 144 | 0 / 144 |
| Sum of medians, one of each cell | 101.36 ms | 99.56 ms |

All 36 changes of method occurred at 1.1 times the old predicted switch. The adjusted policy was faster in 34 of those 36. Summing medians on changed cells gives 28.08 → 25.48 ms, a 9.3% reduction. On the whole panel the reduction is 1.8%. The policies agreed in the other 108 cells, with some timing variation even for identical choices. Considering each process block separately, counts over 10% fell from 18 to 1 and 14 to 1. The zero in the table describes pooled cell medians only. All comparisons use the same Apple arm64 machine. The benefit is concentrated near the switch. The machine, lookup allowance, synthetic sources and normalized shot grid constrain the result. One multiplier is a candidate for calibration on other machines. It is too early to treat 1.25 as a universal constant. No tree, runtime fitting or new production rule was introduced.

![Measured cost near the original switch and transfer of the adjusted estimate](map.png)

## Reproduce

Run from the readout directory with the existing Python environment (NumPy, SciPy and Qulacs, plus Matplotlib for the figure) and the release worker build dependencies described in the earlier studies. Use one numerical thread. For a fresh run use the same worker for both stages. The initial map here used the original ten-coefficient worker at f3b567e. The transfer used the extended worker with both policies. The ten-coefficient interface is preserved. Rerunning the timing commands replaces the local data. To analyze the archived results only, run the report script, transfer script without a worker argument and plot script.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=$(mktemp -d)
python build.py "$out"
python taguchi_map.py "$out/worker"
python taguchi_map_report.py
python taguchi_map_transfer.py "$out/worker"
python taguchi_map_plot.py
```

The same procedure can be used for other selectors. Start with an estimate of the time lost to the current choice. Balance workload factors, sample either side of a predicted switch, and run each eligible method. Add the complementary fraction when interactions matter. Freeze a proposed correction before measuring fresh workloads. Charge decision time and keep a control region where the choice should stay the same. For this sampler the next useful check is a second CPU or WebAssembly with a different memory allowance. The amplitude batch comparison has much less headroom on its current panel.

[WebAssembly transfer of the frozen estimate across three lookup budgets](WASM.md).
