# Testing the predicted sampling crossovers

2026-12-05. The [initial model](COST.md) ranked the methods correctly across widely spaced shot counts. A more stringent test targets the intersections of the predicted cost lines. The other question is whether we can reduce the cost of making the choice itself.

## Price the table from ranks

A combined lookup has one entry for each element of the span of all factor and noise masks. After the first j sources its table has 2 raised to the rank of their masks entries. Combining the next source charges this size times its bin count. Thus the final size and exact work charge depend only on prefix ranks. The original estimator ran the full coordinate planner, allocating coordinate lists, pivots, masks and noise descriptors. The new estimator inserts packed masks into a binary echelon basis, retaining at most 16 independent masks because the lookup limit is 65,536 entries. It stops as soon as the rank or accumulated work exceeds its allowance. It uses fixed stack space for this calculation through 512 output bits. The surrounding API still returns a vector of options. Wider outputs use the original planner. The table builder, floating-point probabilities and sampling code are unchanged.

At each insertion the pivot reduction XORs vectors from the existing span. A zero remainder is dependent. A nonzero remainder has a new pivot and increases the rank by one. This proves equality of every prefix rank with the coordinate planner, independent of its basis order. The same per-source work and retained size then follow. Both paths use checked work arithmetic and the same maximum bin count. No statistical approximation is introduced in the costs. The conversion of those counts into time remains an empirical model.

## Targeted design

The [matrix](cross_matrix.csv) uses an L9 with 24, 72 or 120 wires, rank 7, 10 or 13, one to three packed output words and the three source structures from the [sampler study](SAMPLING.md). Additional output rows are random linear combinations of the first r outputs, preserving rank while increasing packed width. Two fresh seeds (521 and 522) and flip rates 0 and 4% give 36 circuit and noise combinations. Each has a 1 MiB lookup allowance. The [original weights](cost_weights.csv) are frozen. The design uses only structural counts from a single-shot worker run, ignoring all measured times. Each of the five strategies has a predicted cost line. Keep intersections between 2 and 32,768 shots that lie on the lower envelope. Measure at 0.7, 1.0 and 1.4 times each intersection, rounding to a whole shot. The resulting 90 transitions give 270 points. Counts near a tie are deliberately overrepresented. These are dependent cases within 36 workloads.

The matched comparison uses two native release workers built from the same source with the rank-only dispatch enabled or disabled. The script randomizes case order and alternates version order. Each process compiles one layout and runs all five fixed strategies and the selector in rotating order with two warmups and seven timed repetitions. Apple M1 Max, one numerical thread. Source preparation, decision, lookup setup and draws are timed separately. Total includes all four, excluding layout compilation and process startup. [Compressed raw timings](cross_raw.csv.gz) and [case medians](cross_results.csv) include digests and choices in the raw records and relative costs in the summary. The fastest fixed option is chosen by median total time in the same process. The fixed-choice ratio excludes the decision by comparing the corresponding fixed method with that fastest option. The timed ratio charges the actual decision. Timing noise can affect the winner near a tie. Kernel ratios in the CSV exclude common source preparation.

| Estimator | Points | Fastest choice | Within 5% before decision | Decision µs (median) | Fixed choice / best (p95) | Timed / best (p95) | Timed / grouped (RMS) |
|---|---:|---:|---:|---:|---:|---:|---:|
| old, all | 270 | 217 | 245 | 7.209 | 1.066 | 1.366 | 0.879 |
| new, all | 270 | 215 | 247 | 1.584 | 1.073 | 1.124 | 0.804 |
| new, 0.7 | 90 | 90 | 90 | 1.521 | 1.000 | 1.120 | 0.751 |
| new, 1.0 | 90 | 50 | 68 | 1.604 | 1.127 | 1.161 | 0.846 |
| new, 1.4 | 90 | 75 | 89 | 1.605 | 1.042 | 1.091 | 0.811 |

Median decision time fell 78.0%. The geometric mean of matched new/old total times is 0.885. Exact winners differ between versions because the fixed-method timing medians vary, while the actual selections agree throughout. At 70% of the predicted transition the fixed choice is fastest in all 90 cases. At the transition it is fastest in 50 and within 5% in 68. At 140% it is fastest in 75 and within 5% in 89. These results qualify the earlier perfect ranking on a coarse grid. The remaining losses cluster near transitions, especially when combined lookup construction costs more than predicted.

The largest timed loss was 41.1% on 120 wires with repeated masks, rank 13, two output words, zero readout flips and 4,277 shots. A [repeat across nine fresh processes](cross_repeat.csv) gave median total 1,136.21 µs for the selector and 820.17 µs for fixed eight-bit grouping, a 38.5% loss. The model predicted 760.41 µs to prepare the combined table and 64.04 µs for its draws. The fixed combined path measured 1,038.58 µs and 80.75 µs respectively. The grouped prediction was much closer, 62.60 µs setup and 761.92 µs draws versus 55.88 µs and 746.46 µs measured. This localizes most of the error to combined preparation. One possible improvement is to combine independent binary contributions with identical output masks before table expansion. That changes the construction cost and needs its own correctness and timing checks. The empirical selector remains experimental.

Frozen weight file SHA-256 is be9b91c524bf564545cb97e23e48cbb00357f504e145e5725c746e92e29022a6.

## Verification

All 270 cases have identical selected methods, structural feature counts, payloads and digests for each strategy across versions and repeats. Selected streams match their fixed counterparts. Native and WebAssembly tests cover one, two, three, five and eight packed words, dependent masks, several noise rates and the exact byte and work boundaries against the full planner. The prior 36 legacy seeded checks and 18 Qulacs histogram checks also pass. The cost policy stays in the benchmark, and the rank optimization affects only the opt-in estimate. No production dispatch changes.

Rebuild the [current worker](../../reference/README.md#reproduce) and the coordinate-planning comparison. Use the Qulacs environment with SciPy for the benchmark.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 "$p/build_prephase.py" "$d/prerank" prerank
"$QPY" "$p/taguchi_cross.py" design "$d/prerank/worker"
"$QPY" "$p/taguchi_cross.py" run "$d/prerank/worker" "$d/worker"
"$QPY" "$p/taguchi_cross.py" repeat "$d/worker"
```

[Follow-up mapping the source of the crossover error and testing one setup correction](MAP.md).
