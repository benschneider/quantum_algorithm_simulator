# The crossover depends on how much work varies across paths

2026-12-05 · Follow-up to the [coordinate indexing boundary](COORDINATES.md). We held the circuit, addresses and storage limits fixed and timed the path solver and its usual fallback separately. Production now uses a conservative estimate of table work to extend its original allowance when the grouped solver is expected to do substantially more work.

## Where does the crossover fall?

Two 16-wire circuits use the same independent rotations, 192 affine and phase gates, and four added mixing or nonlinear operations. Both have 16 candidate paths per output. On seed 1201 the following medians come from three shuffled repetitions per solver and batch in the [forced screen](visits_screen.csv). All addresses in a batch are distinct. In the scattered circuit, four tables vary with the internal path assignment. In the late circuit, nineteen vary. The number of such tables depends on the specific gates and wires. Their location alone does not determine the cost.

| Distinct outputs | Scattered, paths ms | Scattered, fallback ms | Late, paths ms | Late, fallback ms |
|---:|---:|---:|---:|---:|
| 8,192 | 0.97 | 6.41 | 2.81 | 5.95 |
| 16,384 | 1.81 | 7.34 | 5.51 | 6.68 |
| 32,768 | 3.47 | 8.30 | 10.84 | 6.20 |
| 65,536 | 6.86 | 9.88 | 21.56 | 7.33 |

The late circuit crosses between 16,384 and 32,768 in these samples. The scattered circuit still favors paths at complete export. The earlier cutoff was 8,192 for both. The two timings include the same planning up to the path attempt, with the fallback skipping that attempt. They compare Quantsim routes. Qulacs supplies the reference amplitudes.

## The rule

Keep the original allowance of two vector lengths of path work, bounded at 1,048,576 contributions. Only when that allowance would be exceeded, and the absolute cap still permits the request, estimate how many tables the path evaluator needs. Use the same mask packing logic with weight construction disabled. Let U be the number of outputs to evaluate after filtering and any grouping, P the paths per output, S the shared tables and V the varying tables. Shared factors require one operation per output. Each varying table has one projection per output and one multiplication per path. The new allowance compares 3 U [S + (1 + P)V] with the existing grouped factor visit estimate. The factor of three is an empirical margin. Cost units are approximate. The estimate reserves at least one table of each kind and uses the mask limit at the old boundary. For large batches this is the same eight-mask limit used by execution.

Compute the extension lazily once, including during incremental distinct counting. The absolute work limit, 256-table cap, 16,384-weight chunks, gate validation and numerical kernel remain unchanged. The grouped estimate models merges under gate operations and can overstate cost when factors split. The rule preserves previously admitted batches and the priority of earlier specialized solvers. It cannot correct a poor choice already admitted under the old rule.

## Development and confirmation

The initial [forced sweep](crossover_screen.csv) crossed widths 12 and 16, depths 48 and 192, late and scattered insertions, four and six added gates, five batch sizes and two seeds. The [early boundary check](crossover_boundary.csv) used seeds 1101–1103. We repeated the screen with grouped visit counts. A margin of two admitted 17 additional cells with no losses on that screen. On [different widths and depths](visits_holdout.csv) and the [automatic comparison](model_holdout.csv), four of 35 newly admitted cells became slower in the automatic run. That panel became development data. A margin of three would exclude those four. We fixed it before generating the final panels. Earlier comparisons include [the margin-two boundary](model_boundary.csv), [the margin-two stress test](model_stress.csv) and [the margin-three reused boundary](conservative_boundary.csv).

The [fresh boundary panel](conservative_edge.csv) uses seeds 1261–1263, three orders of rare keys and three repetitions. Each entry below is the median of the nine per-seed and per-order medians. At 16 wires the total batch still has 65,536 outputs. At 12 wires the batch has 4,096. The new rule retained paths through each old boundary. All 18 cells just above their old limits improved.

| Wires | Distinct | Previous ms | Current ms | Peak RSS MiB, previous / current |
|---:|---:|---:|---:|---:|
| 12 | 512 | 0.349 | 0.355 | 3.36 / 3.34 |
| 12 | 513 | 0.743 | 0.384 | 3.55 / 3.39 |
| 16 | 8,191 | 2.630 | 2.629 | 8.27 / 8.23 |
| 16 | 8,192 | 2.533 | 2.498 | 8.27 / 8.23 |
| 16 | 8,193 | 10.983 | 2.592 | 10.11 / 8.50 |

The [fresh distribution panel](conservative_final.csv) used widths 13, 16 and 18, depths 80 and 224, two insertion patterns, four or six added gates, seeds 1281–1282 and four nominal ratios of path work to vector length. We omitted batches larger than 65,536 or the vector length. Two circuits absorbed one added local gate into the product prefix. The matrix validator computes the actual number of post-prefix gates. These 184 cells deliberately concentrate on the previously rejected region. Of 58 newly admitted cells, all had faster three-process medians, with a median speed ratio of 1.96× and minimum of 1.16×. Among cells that still declined, the median previous/current ratio was 0.986×. Extra planning has a cost. The [forced comparison](visits_final.csv) found that the faster route was selected in 106 of 184 cells, up from 48. Many profitable extensions remain unselected. Timings are from one machine, with few seeds and repetitions.

| Wires | Changed cells | Median speedup | Median peak RSS MiB, previous / current |
|---:|---:|---:|---:|
| 13 | 23 | 1.91× | 3.27 / 3.30 |
| 16 | 17 | 3.03× | 6.20 / 3.61 |
| 18 | 18 | 1.38× | 11.71 / 5.55 |

The [stress panel](visits_stress.csv) interleaves two separate circuits with no bridge, one CX bridge or two consecutive cancelling CX bridges. In the [automatic check](conservative_stress.csv), all eight extensions improved, with a median gain of 2.56×. No disconnected case gained admission through the extension. At the old allowance, four disconnected cases already admitted by the old rule were 2.6–4.2× slower than the forced fallback. The fallback can evolve two small factors separately. This is a useful target for a future check of the original allowance.

## Verification and reproduction

Every requested amplitude was checked against Qulacs. Maximum absolute complex error on the path route was 1.19 × 10⁻¹⁶ in the final automatic distribution panel and 1.26 × 10⁻¹⁶ in the fresh boundary panel. The native release suite passed 589 tests with quadratic-stabilizer-index enabled. The WebAssembly library compiled. No dedicated sampling comparison or browser timing was made. The changes affect amplitude batch selection.

Follow the environment and worker build instructions in [COORDINATES.md](COORDINATES.md). Apply disable_extension.patch to a disposable copy for OLD. For TWO apply extension_two.patch to a fresh copy of current sources. NEW uses current sources. In the OLD copy run python build_forced.py with an absolute output directory to build FORCE. That script copies the crate into a temporary directory and injects a benchmark-only environment override. It can skip the path solver, allow up to 4,194,304 contributions or report table counts in a separate untimed process. Other structural and storage limits remain. The public library contains no override. Forced and automatic pairs are interleaved within separate panels. Times include planning and retrieval, excluding parsing, startup and serialization. Peak RSS covers the worker. The first two crossover CSVs predate the visits column.

```sh
for panel in screen holdout stress final; do
  python crossover.py "$FORCE" "$panel" > "visits_$panel.csv"
done
python crossover.py "$FORCE" legacy > crossover_boundary.csv
python crossover.py "$FORCE" screen > crossover_screen.csv
for panel in boundary holdout stress; do
  python crossover.py "$FORCE" "$panel" "$OLD" "$TWO" > "model_$panel.csv"
done
for panel in boundary edge stress final; do
  python crossover.py "$FORCE" "$panel" "$OLD" "$NEW" > "conservative_$panel.csv"
done
python validate_crossover.py
python audit_crossover.py visits_final.csv conservative_final.csv conservative_edge.csv
```

The [factorization follow-up](FACTOR.md) tests the disconnected cases and the role of bridge placement. To reproduce this earlier panel, first apply disable_factor.patch in all disposable copies.
