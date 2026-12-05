# Reusing ordered products when factors join

December 5, 2026. The previous [retained-buffer implementation](rejoin-capacity.md) saved memory on the repeated Toffoli fixture, but took longer on one worker than allocating a fresh tensor. For each output address it recomputed all the source products. The fresh three-factor join also revisited the output once per input. The new method stores the ordered product of the lower factors in a row of the destination. All higher rows use these stored coefficients. The same routine serves fresh joins of three or more factors and joins in retained storage. The direct fresh two-factor path stays unchanged. [Implementation and tests](../../../crates/quantsim_core/src/core/grouped/rejoin.rs)

## Arithmetic and storage

For source lengths a, b and c, the original entry is ((1 × Aᵢ) × Bⱼ) × Cₖ. The intermediate products are identical for every k at the same i and j. The number of complex multiplications in the algorithm falls from 3abc to a + ab + abc. For lengths 2, 2 and 2²⁰ these counts are 12,582,912 and 4,194,310. This counts arithmetic in the source algorithm, excluding compiler transformations. For any number of factors the new count is the sum of the successive prefix lengths. Each source has at least two entries, so this sum is less than twice the final length. The reduction preserves multiplication order, the initial product by complex one, and rounding at each step. No change to normalization, gate execution, split criteria or sampling is required.

| Location of the high input | Storage for the lower product | Traversal |
|---|---|---|
| External to the destination | First output row | Build the lower product there. Fill all other rows and scale the first row last. |
| Retained at the head of the destination | Last output row | Save the last high coefficient. Build the lower product in the last row. Fill disjoint ranges of earlier rows and scale the last row after all readers finish. |

For H high coefficients and a lower row of width W, the last row begins at (H−1)W ≥ H when H,W ≥ 2. It is disjoint from the retained input. If R high coefficients remain unread, rows starting at ceil(R/W) begin at or beyond address R. Filling those rows leaves the unread prefix intact. Repeat on the shorter prefix until only its first coefficient remains. An input retained in the middle of a multi-factor join is handled at the corresponding level of the recursion. Large disjoint ranges use the existing native parallel threshold, and WebAssembly runs sequentially. The method uses the reserved vector, a scalar per recursion level and source references. It introduces no amplitude allocation or new threshold.

## Repeated joins

Median complete grouped evolution before / after in milliseconds, with the same storage policy on both sides. Peak RSS is the largest process high-water mark across both worker counts for each build in MiB. Five alternating fresh processes per configuration, release builds on Apple M1 Max. Timers include preparation and gates after circuit construction, excluding export and sampling. The [fixture](rejoin_capacity.rs) adds eight gates after the initial split, causing four joins. Its tight budget covers the first large join and both live inputs. The earlier build already reused capacity. [All 28 cases](prefix-rejoin.csv)

| Wires | Extra gate | Storage | 1 worker (ms) | 4 workers (ms) | Peak RSS (MiB) |
|---:|---|---|---:|---:|---:|
| 12 | Toffoli | fresh | 0.168 / 0.141 | 0.166 / 0.139 | 2.3 / 2.3 |
| 12 | Toffoli | tight | 0.195 / 0.133 | 0.197 / 0.136 | 2.3 / 2.2 |
| 18 | Toffoli | fresh | 8.687 / 6.728 | 7.014 / 5.021 | 12.8 / 12.8 |
| 18 | Toffoli | tight | 10.549 / 6.658 | 8.911 / 5.049 | 6.7 / 6.7 |
| 22 | Toffoli | fresh | 147.199 / 115.017 | 100.884 / 61.875 | 115.0 / 115.0 |
| 22 | Toffoli | tight | 173.097 / 111.628 | 79.431 / 58.119 | 67.0 / 66.9 |
| 22 | CZ | fresh | 61.515 / 61.863 | 59.879 / 54.978 | 99.0 / 99.0 |
| 22 | CZ | tight | 69.997 / 66.946 | 59.414 / 58.105 | 67.0 / 67.0 |
| 22 | CX | fresh | 94.834 / 95.373 | 53.816 / 49.069 | 99.0 / 99.0 |
| 22 | CX | tight | 101.743 / 98.712 | 50.005 / 47.595 | 67.0 / 66.9 |

At 22 wires, the tight eight-Toffoli run took 35.5% less time on one worker and 26.8% less on four. Its peak stayed near 67 MiB. Fresh joins also improved. Two-factor controls moved less and include small regressions. Their fresh tensor kernel is unchanged. The larger relative gains on the Toffoli fixture follow from the additional repeated lower products.

## Fully populated factors in different orders

The [order fixture](tensor_order.rs) prepares three independent factors using Rx, Ry and CX, then connects them with one Toffoli. The runner checks that the output is a single group with every amplitude nonzero. Its budget covers the fresh output plus all three inputs. One byte less fails at the last gate. Sizes describe the low, middle and high fields in the joined tensor. Moving the largest factor also changes the prepared circuit. Compare the two builds within each row. Same timing protocol as above. [Samples](prefix-order.csv)

| Wires | Factor widths | 1 worker (ms) | 4 workers (ms) | Peak RSS (MiB) |
|---:|---|---:|---:|---:|
| 12 | 8 / 2 / 2 | 0.043 / 0.038 | 0.046 / 0.037 | 2.2 / 2.3 |
| 12 | 2 / 8 / 2 | 0.043 / 0.039 | 0.044 / 0.039 | 2.2 / 2.3 |
| 12 | 2 / 2 / 8 | 0.043 / 0.038 | 0.043 / 0.038 | 2.2 / 2.3 |
| 12 | 4 / 4 / 4 | 0.041 / 0.037 | 0.042 / 0.036 | 2.2 / 2.3 |
| 18 | 14 / 2 / 2 | 1.625 / 1.099 | 1.481 / 0.915 | 7.1 / 7.1 |
| 18 | 2 / 14 / 2 | 1.520 / 0.984 | 1.375 / 0.815 | 7.1 / 7.1 |
| 18 | 2 / 2 / 14 | 1.632 / 1.082 | 1.452 / 0.915 | 7.1 / 7.1 |
| 18 | 6 / 6 / 6 | 1.561 / 0.988 | 1.355 / 0.776 | 6.6 / 6.6 |
| 22 | 18 / 2 / 2 | 24.903 / 16.345 | 20.854 / 19.383 | 74.8 / 74.9 |
| 22 | 2 / 18 / 2 | 24.576 / 16.225 | 21.026 / 16.419 | 74.8 / 75.0 |
| 22 | 2 / 2 / 18 | 24.670 / 15.619 | 21.141 / 10.367 | 74.8 / 75.0 |
| 22 | 7 / 7 / 8 | 23.805 / 14.492 | 18.846 / 8.986 | 66.9 / 67.0 |

Every layout improved at each tested worker count. The gain from extra workers depends on the factor order. In the updated 18 / 2 / 2 case at 22 wires, one worker took 16.35 ms and four took 19.38 ms. For 7 / 7 / 8 the corresponding times were 14.49 and 8.99 ms. These are complete evolution times, including the preparation of the individual factors and the controlled gate.

## Time spent in the joins

An instrumented build timed reservation and population of the tensor or expansion of the retained buffer, before retiring the input metadata. Only joins with three distinct inputs contributed. A trace verified the retained flag, field widths and number of joins. Values are the median of the sum of these times in milliseconds over four alternating runs per build at 22 wires. [Stage samples](prefix-stages.csv)

| Factor widths | Policy | Joins | 1 worker (ms) | 4 workers (ms) |
|---|---|---:|---:|---:|
| 18/2/2 | fresh | 1 | 17.000 / 8.085 | 16.878 / 14.631 |
| 2/18/2 | fresh | 1 | 16.933 / 7.937 | 16.718 / 11.688 |
| 2/2/18 | fresh | 1 | 16.886 / 7.390 | 16.916 / 5.864 |
| 7/7/8 | fresh | 1 | 16.718 / 7.125 | 16.715 / 5.981 |
| 1/1/20 | fresh | 4 | 45.637 / 13.140 | 46.712 / 7.770 |
| 1/1/20 | tight | 4 | 75.297 / 12.446 | 28.807 / 7.205 |

For the tight eight-Toffoli circuit, the four joins saved 62.85 ms in the one-worker profile. The uninstrumented full circuit saved 61.47 ms. On four workers the corresponding savings were 21.60 and 21.31 ms. The populated 18 / 2 / 2 layout has a longer four-worker join than its single-worker equivalent in the updated build. The difference occurs during tensor construction itself. The stage timing alone cannot distinguish page initialization, scheduling and arithmetic costs.

## Verification and an independent budget issue

The 28 repeated-join cases and 12 populated cases cover 37,814,272 complex amplitudes and 10,240 seeded shots per comparison. Each native build and worker count matched by digest for every case. Both memory policies were checked on the repeated joins. WebAssembly output bytes matched its own baseline across all 40 cases, and its populated-factor digest matched native as well. The [pre-existing signed zero differences](rejoin-capacity.md#correctness-and-replay) in the repeated CZ fixtures remain, with identical numerical values and shots. A budget one byte below the initial join remained rejected at the expected gate.

All 369 native core tests passed. The new tests compare the ordered product at every possible retained position and with fresh storage, across 64 small three-factor shapes and up to six inputs. They verify pointers, capacity, signed zeros and subnormal values. Parallel tests exercise two and three inputs. The 57 general mixed fixtures matched their previous exports at one and four workers. The H₂ sweep reproduced all 371,712 trial amplitudes and 18 final energies at one, five and nine geometry workers. Clippy reported 18 existing warnings.

A separate test found an allocation-policy issue in both the baseline and candidate. Start with the 12-wire [position fixture](release_position.rs) at bit 11 in state zero. Append CX(0,4), CX(0,5), CX(0,4), releasing a second leaf and then rejoining the two successively. At 67,584 and 81,919 bytes both builds succeed. At 81,920 and 98,303 bytes both fail at step 16. At 98,304 bytes both succeed. With the intermediate budget the second split can allocate a fresh 16 KiB remainder and discard the reusable 64 KiB buffer. After rejoining one wire, the last join needs a fresh 64 KiB output beside a live 32 KiB input. The smaller budget keeps the original capacity and can reuse it twice. This is an admission issue independent of the prefix arithmetic and is addressed in the [subsequent budget comparison](budget-boundary.md). To replay from that checkout, first apply its baseline patch in a separate copy.

## Replay

Apply the [baseline patch](prefix-baseline.patch) to a separate copy of the measured source. Use the [native and portable build commands](rejoin-capacity.md#correctness-and-replay) in each checkout. Build a second native worker with tensor_order.rs as the input source. The portable module contains both fixtures. Run these comparisons with the respective binary paths. For stage profiling insert a timer around the block assigning the destination vector in GroupedState::join and record only the three-input joins.

```sh
bench=docs/benchmarks/dense-crossover
python3 "$bench/compare_prefix.py" /tmp/rejoin-before/worker /tmp/rejoin-after/worker
python3 "$bench/compare_prefix.py" --order /tmp/order-before/worker /tmp/order-after/worker
for mode in --prefix --order; do
  node "$bench/compare_rejoin_web.cjs" /tmp/rejoin-before/worker.wasm /tmp/rejoin-after/worker.wasm "$mode"
done
```
