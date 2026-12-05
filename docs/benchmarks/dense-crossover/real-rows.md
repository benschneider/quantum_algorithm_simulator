# Proving that real rounded rows cannot split

December 5, 2026. The [row comparison](row-check.md) found that undoing every edge of a 22-wire Ry star leaves the entire 4,194,304-entry factor in memory. Ideally this is a product state. The stored amplitudes were formed by a sequence of rounded products. The grouped splitter requires a single stored complex multiplier to reproduce every entry of one row from the other exactly. The rounded values can violate this requirement by a few units in the last place. This is a property of the stored arithmetic. It is insufficient evidence of physical entanglement.

A [follow-up on block planning](order-search.md) measures the first and repeated searches before the projected lookup.

## Bracketing the multiplier

The [new check](../../../crates/quantsim_core/src/core/grouped/real_rows.rs) applies to columns with two exactly real values. For a successful split with a finite complex ratio r, the real part of the product of a real x and r equals the rounded product x·Re(r), up to the sign of a zero. Taking absolute values gives a necessary condition. There must be one nonnegative binary64 multiplier t = |Re(r)| such that fl(|x|·t) = |y| for every such column. Ignore complex columns. Check both orientations since the full splitter uses a pivot to select the row to keep.

For positive finite anchor magnitudes a and b, let t₀ = fl(b/a). Inspect its two predecessors and two successors. Require the outer products to bracket b strictly, fl(a·t₋₂) < b < fl(a·t₊₂). With IEEE binary64 round-to-nearest, multiplication by positive a is monotone. Every possible multiplier is therefore one of t₋₁, t₀ and t₊₁. This argument uses the explicitly verified bracket and needs no assumption that division recovers the original multiplier. A non-normal quotient, a failed bracket in either direction, equal anchor magnitudes or a nonreal anchor causes the check to decline. Retain candidates reproducing the anchor, then remove candidates that fail any other real column. Only empty candidate sets in both orientations rule out the original split. This proof uses the same binary64 multiplication and equality as the full row check. It introduces no tolerance and never authorizes detaching a wire. The finite-state assumption matches the existing [minor bound](split-minors.md).

## Two applications

The [full grouped solver](../../../crates/quantsim_core/src/core/grouped/split.rs) tries the bracket check on the existing probe columns when the determinant bound is inconclusive. A proof for every wire skips the full pivot search. Full-state storage, row transfer, seed order and exact equality criteria are unchanged. The name of the internal predicate now reflects its actual meaning, whether every wire resists the stored split test.

For [selected amplitude queries](../../../crates/quantsim_core/src/core/grouped/phase_batch.rs), the original projection and its alternative-column retry keep their priority. On failure with an unequal real prepared pair, a final retry can combine the determinant and real-row proofs. The [selector](../../../crates/quantsim_core/src/core/compact/amplitude.rs) tries the existing block contraction before this additional retry. This preserves its higher-precision rotation coefficients and its previous outputs. The retry runs only if blocks decline or the query exceeds the block limit. If any affected wire at any phase lacks a proof, ordinary compact evolution takes over.

Repacking retains the original columns. The last retry adds at most 16 groups of n+1 addresses, subject to the original 8 MiB cap on initial complex slots and a projected slot count strictly smaller than the largest prospective dense factor. Up to half the groups use two-bit points, shared between the corresponding wires. The remaining groups use a spread of bit patterns and their single-bit flips. Two-bit points can stay real through later phases that affect unrelated pairs. Using only spread patterns caused the 16- and 20-wire seeded tails to decline in the pilot. Probe choice affects eligibility and cost, and every acceptance checks the actual rounded values. Caller addresses and duplicates stay in order. The storage cap excludes metadata, output, block planning and process overhead. On failure the original fallback retains its own memory requirements.

## Public batch comparison

Ry(0.21 + 0.09q) at each wire, CZ star and then the same edges in reverse order (unequal). Forward removes the edges in their original order. Chain, tree and shuffle change the initial edges, with seed 311 for the tree and the shuffle. Triple appends CCZ on wires 0, 1 and n−1 to the fully cancelled star. Tail appends 128 seeded CZPow gates to the fully cancelled star. Mixed prepares the final leaf with H. Tilted, ring, mix, cancel and detach are [previous controls](alternate-phase.md). [Fixture definitions](schedule_prefix.rs)

Same [protocol](projected-phase.md), four paired rounds alternating worker and build order. Fresh public queries include validation, solver selection, execution and amplitude lookup. Median warm milliseconds before / after across per-process medians of four calls. Peak MiB is maximum process RSS with four configured workers including serialization, with no separate full export. The projected calculation itself uses one thread. Local release source based on d845f84, Apple M1 Max, Rust 1.99.1. [First calls, warm medians, methods and output digests](real-rows-final.csv)

| Wires | Case | Queries | New method | 1 worker ms | 4 workers ms | 8 workers ms | Peak MiB |
|---:|---|---:|---|---:|---:|---:|---:|
| 16 | unequal | 64 | Blocks | 0.5142 / 0.5174 | 0.5253 / 0.5358 | 0.5391 / 0.5616 | 3.55 / 3.53 |
| 16 | real-forward | 64 | Blocks | 0.6068 / 0.6021 | 0.5987 / 0.6082 | 0.6017 / 0.6027 | 3.59 / 3.58 |
| 16 | real-chain | 64 | Compact | 0.0466 / 0.0464 | 0.0459 / 0.0462 | 0.0461 / 0.0463 | 2.73 / 2.77 |
| 16 | real-tree | 64 | Blocks | 0.4951 / 0.4987 | 0.4960 / 0.5029 | 0.4989 / 0.4984 | 3.53 / 3.53 |
| 16 | real-shuffle | 64 | Blocks | 0.5053 / 0.5026 | 0.5042 / 0.5059 | 0.5048 / 0.5016 | 3.55 / 3.58 |
| 16 | real-triple | 64 | ProjectedPhase | 0.7693 / 0.0539 | 0.3834 / 0.0532 | 0.5233 / 0.0534 | 5.36 / 2.95 |
| 16 | real-tail | 64 | ProjectedPhase | 5.9135 / 3.4322 | 4.4576 / 3.4395 | 5.3247 / 3.4187 | 8.16 / 3.72 |
| 16 | tilted | 64 | ProjectedPhase | 0.0337 / 0.0336 | 0.0338 / 0.0328 | 0.0333 / 0.0330 | 2.66 / 2.70 |
| 20 | unequal | 64 | Blocks | 0.6524 / 0.6580 | 0.6559 / 0.6601 | 0.6524 / 0.6573 | 3.58 / 3.61 |
| 20 | real-forward | 64 | Blocks | 0.7608 / 0.7626 | 0.7565 / 0.7594 | 0.7608 / 0.7633 | 3.64 / 3.66 |
| 20 | real-chain | 64 | Compact | 0.0562 / 0.0568 | 0.0563 / 0.0570 | 0.0569 / 0.0568 | 2.73 / 2.77 |
| 20 | real-tree | 64 | Blocks | 0.6334 / 0.6393 | 0.6310 / 0.6345 | 0.6361 / 0.6485 | 3.55 / 3.59 |
| 20 | real-shuffle | 64 | Blocks | 0.6363 / 0.6419 | 0.6368 / 0.6398 | 0.6396 / 0.6403 | 3.55 / 3.55 |
| 20 | real-triple | 64 | ProjectedPhase | 13.3696 / 0.0760 | 6.0650 / 0.0773 | 4.5094 / 0.0778 | 39.47 / 3.08 |
| 20 | real-tail | 64 | ProjectedPhase | 57.8118 / 5.5411 | 28.5336 / 5.5504 | 20.8221 / 5.5542 | 40.34 / 3.94 |
| 20 | tilted | 64 | ProjectedPhase | 0.0390 / 0.0388 | 0.0391 / 0.0394 | 0.0389 / 0.0391 | 2.69 / 2.70 |
| 22 | unequal | 64 | Blocks | 0.7182 / 0.7232 | 0.7185 / 0.7214 | 0.7271 / 0.7296 | 3.64 / 3.64 |
| 22 | real-forward | 64 | Blocks | 0.8490 / 0.8558 | 0.8507 / 0.8495 | 0.8508 / 0.8516 | 3.72 / 3.70 |
| 22 | real-chain | 64 | Compact | 0.0605 / 0.0612 | 0.0613 / 0.0610 | 0.0608 / 0.0613 | 2.75 / 2.78 |
| 22 | real-tree | 64 | Blocks | 0.6994 / 0.7017 | 0.6991 / 0.7011 | 0.7021 / 0.7039 | 3.61 / 3.67 |
| 22 | real-shuffle | 64 | Blocks | 0.6992 / 0.7076 | 0.7018 / 0.7040 | 0.6997 / 0.7052 | 3.59 / 3.53 |
| 22 | real-triple | 64 | ProjectedPhase | 60.9574 / 0.0888 | 35.8870 / 0.0892 | 24.8026 / 0.0891 | 131.59 / 3.16 |
| 22 | real-tail | 64 | ProjectedPhase | 249.6357 / 21.7580 | 112.5994 / 21.7080 | 103.5315 / 21.7236 | 134.44 / 3.94 |
| 22 | tilted | 64 | ProjectedPhase | 0.0422 / 0.0422 | 0.0423 / 0.0422 | 0.0418 / 0.0422 | 2.72 / 2.75 |
| 16 | undo | 64 | Compact | 0.0149 / 0.0150 | 0.0147 / 0.0151 | 0.0146 / 0.0152 | 2.48 / 2.53 |
| 16 | real-mixed | 64 | Blocks | 0.5275 / 0.5253 | 0.5228 / 0.5258 | 0.5227 / 0.5134 | 3.53 / 3.52 |
| 16 | ring | 64 | ProjectedPhase | 0.0699 / 0.0691 | 0.0690 / 0.0690 | 0.0694 / 0.0693 | 2.73 / 2.80 |
| 16 | mix | 64 | Compact | 4.5135 / 4.5894 | 3.9668 / 3.9361 | 4.6903 / 5.3377 | 8.27 / 8.09 |
| 16 | cancel | 64 | ProjectedPhase | 5.1526 / 3.2182 | 4.3040 / 3.2116 | 4.8208 / 3.1793 | 8.09 / 3.78 |
| 16 | detach | 64 | ProjectedPhase | 5.2636 / 3.2586 | 4.1767 / 3.2599 | 4.9029 / 3.3014 | 8.20 / 3.83 |
| 20 | unequal | 1 | Blocks | 0.4147 / 0.4167 | 0.4166 / 0.4120 | 0.4160 / 0.4165 | 3.36 / 3.36 |
| 20 | unequal | 4097 | ProjectedPhase | 13.2788 / 0.4415 | 6.0789 / 0.4408 | 5.6796 / 0.4434 | 36.92 / 5.73 |

For the 22-wire triple at four workers, the time falls from 35.887 ms to 89.2 µs and the peak falls from 131.59 to 3.16 MiB. The plain unequal case retains blocks at about 0.72 ms. The 20-wire 4,097-query batch improves from 6.08 to 0.44 ms.

A [diagnostic bypass](real-rows-bypass.csv) isolates the unsuccessful block search for the seeded tail. In a separate candidate copy, add `retry.is_none() &&` to the block admission condition in compact/amplitude.rs and run compare_projected_phase.py with `--real-tail` on the normal and bypass binaries. At four workers the median falls from 3.397 to 0.119 ms at 16 wires, 5.537 to 0.156 ms at 20 wires and 22.207 to 0.180 ms at 22 wires. All output bytes match on these three fixtures, where both builds report ProjectedPhase. This bypass was excluded from production because successful block plans have different coefficient precision. A way to reject provably unsuccessful block searches earlier could retain these gains.

## Full-state comparison

Explicit grouped evolution of the [previous undo suite](row-check.md), excluding export and sampling. Four rounds at one and four workers. The equal-amplitude and imaginary inputs permit genuine splits. The unequal Ry star remains one group. Peak reflects the full expansion during growth. [Raw samples](real-rows-schedule.csv) and [additional mixed controls](real-rows-control.csv).

| Wires | Case | 1 worker ms | 4 workers ms | Peak MiB |
|---:|---|---:|---:|---:|
| 20 | undo | 3.782 / 3.928 | 2.986 / 2.619 | 36.66 / 38.69 |
| 20 | forward | 4.415 / 4.458 | 3.612 / 3.132 | 36.69 / 38.70 |
| 20 | shuffle | 3.907 / 4.030 | 3.105 / 2.766 | 38.67 / 38.72 |
| 20 | imaginary | 3.774 / 3.926 | 2.981 / 2.583 | 36.67 / 36.70 |
| 20 | unequal | 12.909 / 6.183 | 6.043 / 3.077 | 36.73 / 36.75 |
| 20 | tilted | 22.442 / 23.081 | 9.355 / 8.769 | 36.69 / 34.73 |
| 22 | undo | 15.271 / 15.853 | 11.150 / 9.101 | 134.77 / 134.75 |
| 22 | forward | 17.344 / 17.576 | 13.356 / 11.099 | 134.75 / 134.80 |
| 22 | shuffle | 15.677 / 16.206 | 11.439 / 9.431 | 134.75 / 134.75 |
| 22 | imaginary | 15.267 / 15.848 | 11.285 / 9.089 | 134.75 / 134.80 |
| 22 | unequal | 58.986 / 31.051 | 27.366 / 13.496 | 134.72 / 132.83 |
| 22 | tilted | 118.113 / 119.341 | 46.754 / 44.599 | 132.83 / 132.81 |

At 22 wires the four-worker unequal case improves from 27.37 to 13.50 ms, with effectively unchanged peak memory. The full factor is still stored. The one-worker equal-amplitude undo control was 3.8% slower in this sample. Its four-worker time varied across builds and was lower in the final measurement. No general speed claim follows for circuits with genuine detachment.

## Wider cancelled stars with a final CCZ

One configured worker, 64 selected outputs, same triple fixture. The scalar reference multiplies in the grouped join order and applies the original signs at each address. It shares the singleton preparations with Quantsim. No full dense state is generated at these widths. [Raw data](real-rows-wide.csv)

| Wires | Gates | Initial complex slots on retry | First ms | Warm ms | Peak MiB |
|---:|---:|---:|---:|---:|---:|
| 32 | 95 | 21792 | 0.242 | 0.157 | 3.58 |
| 64 | 191 | 82496 | 0.698 | 0.527 | 5.14 |
| 100 | 299 | 197300 | 1.488 | 1.193 | 7.03 |
| 128 | 383 | 320640 | 2.432 | 1.935 | 10.27 |

## Numerical accuracy and compatibility

The first pilot tried the real-row projection before blocks. It changed all 64 output values of the simple unequal star at each of 16, 20 and 22 wires. The [block coefficients](../../../crates/quantsim_core/src/core/compact/blocks/network.rs) evaluate the stored binary32 angle with binary64 trigonometry. Grouped preparation normalizes the binary32 registry coefficients. The final implementation preserves the previously selected arithmetic on the tested cases.

The [independent reference](check_real_precision.py) evaluates the product of sines and cosines at the exact stored angles using mpmath 1.3.0 with 60 decimal digits. It uses the ideal cancellation of CZ pairs and applies the CCZ sign to the triple fixture. The cases share the same ideal amplitude magnitudes. Maximum absolute difference and relative L2 error use 64 evenly spaced addresses at four configured workers. Relative L2 is the Euclidean error norm divided by the reference norm over the selected batch. These results concern the prepared amplitudes for the specified angles. They do not estimate errors over all possible states. [Raw data](real-rows-accuracy.csv)

| Wires | Case | Method | Maximum absolute error | Relative batch L2 |
|---:|---|---|---:|---:|
| 16 | unequal | Blocks | 2.706e-17 | 2.151e-16 |
| 16 | real-triple | ProjectedPhase | 5.315e-09 | 4.794e-08 |
| 20 | unequal | Blocks | 1.437e-17 | 6.747e-16 |
| 20 | real-triple | ProjectedPhase | 1.381e-09 | 7.555e-08 |
| 22 | unequal | Blocks | 1.145e-18 | 2.127e-16 |
| 22 | real-triple | ProjectedPhase | 2.468e-10 | 6.018e-08 |

## WebAssembly

Node 22.16.0, 64 addresses with construction and serialization. Median milliseconds before / after for eight alternating rounds after 24 warmups. Every output byte matched. [Raw data](real-rows-web.csv)

| Case | 16 wires | 20 wires |
|---|---:|---:|
| tilted | 0.1518 / 0.1516 | 0.0793 / 0.0808 |
| unequal | 0.7698 / 0.7743 | 0.9424 / 0.9500 |
| real-forward | 0.8730 / 0.8575 | 1.0800 / 1.0806 |
| real-chain | 0.1076 / 0.1143 | 0.1083 / 0.1123 |
| real-tree | 0.7227 / 0.7221 | 0.9033 / 0.9021 |
| real-shuffle | 0.7329 / 0.7305 | 0.9148 / 0.9091 |
| real-mixed | 0.7463 / 0.7448 | 0.9420 / 0.9302 |
| real-triple | 1.6273 / 0.0810 | 31.7335 / 0.1140 |
| real-tail | 9.2948 / 4.3052 | 120.1194 / 6.9129 |

## Verification and replay

399 native core tests passed. New tests generate 100,000 candidate real inputs over arbitrary binary64 exponents, retaining finite rounded products and checking both orientations. They check an incompatible three-ulp example, extreme exponents, signed zeros, nonreal columns, actual detachment followed by reconnection, and block priority. All 65,536 amplitudes of a 16-wire cancelled star followed by CCZ match grouped in reversed batches. Scalar references cover 32, 64, 100 and 128 wires. The 32 native batch fixtures match the previous build byte for byte across one, four and eight workers. The [separate full export check](real-rows-shots.csv) compares every amplitude and 128 ordered shots at seed 53 on 24 fixtures at one and four workers. The [H₂ check](real-rows-h2.csv) matched all 371,712 trial amplitudes by digest and 18 final energies at one, three and nine geometry workers. Clippy retained 18 existing warnings. Browser interaction and deployment were outside the test.

Apply the [baseline patch](real-rows-baseline.patch) to a separate copy. Build phase_query.rs, schedule_prefix.rs and wasm_phase_query.rs in each tree as in [the earlier replay](local-phase.md#verification-and-replay). Use compare_projected_phase.py, check_alternate_shots.py and compare_phase_query_web.cjs with `--real` following the two paths. For the wider sweep first confirm the candidate test `wide_real_retry_matches_scalar_ordered_product` passes, then run compare_projected_phase.py with `--wide CANDIDATE --real`. The baseline can attempt exponential allocation at those widths. Run check_real_precision.py with the candidate query binary. Use compare_schedule.py with the schedule binaries and `--undo --threads 1 4` followed by `--phase --threads 1 4` in a separate run. Use the [H₂ driver](../chemistry-readout/layout-loads.md#accuracy-and-replay) with counts 1, 3 and 9.
