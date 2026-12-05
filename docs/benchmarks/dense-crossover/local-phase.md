# Wire-local preparation between diagonal interactions

December 5, 2026. The [previous projection](alternate-phase.md) required all single-wire preparation to end before the first column containing a multi-wire phase. A late H on a spectator caused the same fallback as a late H on the entangled hub. Each wire now has its own preparation boundary.

## When a wire joins a group

The [batch planner](../../../crates/quantsim_core/src/core/grouped/phase_batch.rs) uses the ordinary singleton update until the first phase with at least two varying operands involving that wire. It freezes that wire's amplitude pair at this point. Any earlier operation on this pair was independent of the other factors and leaves the factor in its original position. The phase replay joins the frozen pairs in the same order as grouped evolution. It verifies nonseparability at every interaction, including the existing optional retry with alternative columns. A local gate can occur after any number of interactions elsewhere. A phase joining this wire to the group later uses its updated values. A matrix gate on an already joined wire still declines. The register, storage and fallback rules of [the first implementation](projected-phase.md) apply.

Both evaluators use the [same coefficient and active-operand rules](../../../crates/quantsim_core/src/core/grouped/phase_update.rs). A certified zero suppresses the entire phase. A certified one drops out of its operand list. If every operand is one, the first operand receives the global phase. A single remaining independent operand gets the ordinary singleton phase update, including its eigenstate certificate. The planner uses the same gate-history certificate as the grouped solver and never makes this decision from a small amplitude threshold. The first nontrivial join fixes the time at which the wire stops being available for these singleton rules. Column order and reductions are recorded at the time of each operation.

## Why an H on the hub still falls back

The grouped solver rounds the registered coefficients to binary32, updates the pairs in binary64, and normalizes the entire joined factor by an ordered sum of squared magnitudes. A query for a single output cannot in general recover this rounded divisor from two input values. For a singleton, the two entries cover the entire norm and the existing update supplies the exact result. This distinction depends on the factor containing the target at that step.

The [diagnostic](terminal_h_accuracy.rs) compares the ideal binary64 expression (a ± b)/√2 with ordinary grouped execution after H on the hub of the tilted star. The two inputs come from the public pre-H batch. The discrepancy includes the coefficient, arithmetic order and normalization conventions together. This measures agreement with grouped, with no independent high-precision reference. [Raw results](local-phase-diagnostic.csv)

| Wires | Bitwise differences out of 64 | Largest absolute difference | Relative batch L2 difference |
|---:|---:|---:|---:|
| 12 | 64 | 2.22e-16 | 7.19e-16 |
| 16 | 64 | 6.94e-17 | 7.22e-16 |
| 20 | 64 | 1.35e-16 | 8.75e-15 |
| 22 | 64 | 2.86e-17 | 6.91e-15 |

## Native batch timing

Same [timing protocol](projected-phase.md) and [seeded star](schedule_prefix.rs). Interleaved prepares each leaf with Ry immediately before its hub edge, retaining the 128 seeded CZPow gates at the end. Spectator prepares an (n−1)-wire star, completes the seeded phases, and applies H to the remaining wire. Latejoin follows that H with a CRz linking it to the hub. Zero and one use the last wire as a fixed input to a terminal CCZPow on it and two star wires. Hub applies H to the hub of the (n−1)-wire star. Tilted is the original phase star. The H-prepared control is labeled 128. Ring and detach are the [earlier cancellation controls](alternate-phase.md).

Apple M1 Max, Rust 1.99.1, release builds of the local tree based on d845f84. Four paired rounds with alternating build and worker order. Median warm milliseconds before / after across the per-process medians of four calls. Each public call validates, plans, evolves and reads a fresh batch. Peak MiB is the maximum process RSS with four configured workers, including result serialization. Projection runs on one thread. [Raw measurements and digests](local-phase-final.csv)

| Wires | Case | Queries | New method | 1 worker ms | 4 workers ms | 8 workers ms | Peak MiB |
|---:|---|---:|---|---:|---:|---:|---:|
| 16 | interleaved | 64 | ProjectedPhase | 4.2283 / 0.0341 | 3.8257 / 0.0331 | 4.5055 / 0.0339 | 8.02 / 2.69 |
| 16 | spectator | 64 | ProjectedPhase | 3.5434 / 0.0330 | 3.5455 / 0.0327 | 3.5425 / 0.0326 | 4.73 / 2.73 |
| 16 | zero | 64 | ProjectedPhase | 0.6868 / 0.0330 | 0.6866 / 0.0326 | 0.6870 / 0.0330 | 4.03 / 2.72 |
| 16 | one | 64 | ProjectedPhase | 0.6983 / 0.0336 | 0.6972 / 0.0326 | 0.6951 / 0.0325 | 4.03 / 2.72 |
| 16 | latejoin | 64 | ProjectedPhase | 3.6346 / 0.0330 | 3.6338 / 0.0334 | 3.6306 / 0.0330 | 5.80 / 2.73 |
| 16 | tilted | 64 | ProjectedPhase | 0.0332 / 0.0336 | 0.0331 / 0.0334 | 0.0328 / 0.0334 | 2.61 / 2.70 |
| 20 | interleaved | 64 | ProjectedPhase | 26.8995 / 0.0391 | 13.8443 / 0.0406 | 11.9932 / 0.0387 | 38.25 / 2.70 |
| 20 | spectator | 64 | ProjectedPhase | 12.5437 / 0.0387 | 6.7692 / 0.0392 | 7.6880 / 0.0382 | 24.20 / 2.73 |
| 20 | zero | 64 | ProjectedPhase | 9.4684 / 0.0386 | 4.0496 / 0.0382 | 4.7547 / 0.0379 | 23.55 / 2.72 |
| 20 | one | 64 | ProjectedPhase | 9.7379 / 0.0390 | 3.7831 / 0.0394 | 4.8377 / 0.0386 | 23.55 / 2.73 |
| 20 | latejoin | 64 | ProjectedPhase | 13.3515 / 0.0384 | 7.4616 / 0.0389 | 8.1215 / 0.0382 | 40.20 / 2.73 |
| 20 | tilted | 64 | ProjectedPhase | 0.0382 / 0.0384 | 0.0380 / 0.0385 | 0.0380 / 0.0390 | 2.64 / 2.69 |
| 22 | interleaved | 64 | ProjectedPhase | 134.1729 / 0.0415 | 75.4293 / 0.0420 | 57.2873 / 0.0415 | 134.30 / 2.73 |
| 22 | spectator | 64 | ProjectedPhase | 60.2356 / 0.0414 | 35.0455 / 0.0415 | 27.2562 / 0.0408 | 70.23 / 2.77 |
| 22 | zero | 64 | ProjectedPhase | 51.3890 / 0.0413 | 25.1978 / 0.0410 | 18.0545 / 0.0412 | 67.59 / 2.73 |
| 22 | one | 64 | ProjectedPhase | 51.8799 / 0.0416 | 26.2600 / 0.0424 | 18.4876 / 0.0418 | 67.61 / 2.77 |
| 22 | latejoin | 64 | ProjectedPhase | 63.8418 / 0.0409 | 38.3061 / 0.0414 | 29.3166 / 0.0416 | 134.31 / 2.75 |
| 22 | tilted | 64 | ProjectedPhase | 0.0413 / 0.0409 | 0.0417 / 0.0412 | 0.0417 / 0.0410 | 2.67 / 2.73 |
| 16 | hub | 64 | Compact | 3.5858 / 3.5939 | 3.5905 / 3.5971 | 3.5839 / 3.5839 | 4.77 / 4.67 |
| 16 | detach | 64 | Compact | 5.1689 / 5.1785 | 4.1206 / 4.1574 | 4.8945 / 4.9395 | 8.17 / 8.09 |
| 16 | ring | 64 | ProjectedPhase | 0.0683 / 0.0685 | 0.0687 / 0.0683 | 0.0689 / 0.0683 | 2.70 / 2.73 |
| 16 | 128 | 64 | Compact | 0.0655 / 0.0654 | 0.0662 / 0.0653 | 0.0668 / 0.0664 | 2.70 / 2.70 |
| 20 | interleaved | 1 | ProjectedPhase | 26.7967 / 0.0331 | 13.5593 / 0.0332 | 12.0522 / 0.0325 | 38.12 / 2.67 |
| 20 | interleaved | 4097 | ProjectedPhase | 22.5677 / 0.4544 | 9.2574 / 0.4570 | 7.8399 / 0.4484 | 38.52 / 5.61 |

At 22 wires the four-worker interleaved case improves by about 1,800×. Its 42.0 µs warm time is close to the 41.2 µs of the same circuit prepared in one section. The independent late H followed by a join takes 41.4 µs. The H on the already joined hub retains its previous solver.

## Wider interleaved stars

One configured worker, 64 selected amplitudes. The scalar reference uses the corresponding star with all preparation at the beginning, with direct ordered multiplications at each address. It shares preparation and phase coefficients with Quantsim. Checked both stars and rings at each width. Dense execution was omitted. [Raw measurements](local-phase-wide.csv)

| Wires | Gates | Initial complex slots | First ms | Warm ms | Peak MiB |
|---:|---:|---:|---:|---:|---:|
| 32 | 191 | 5152 | 0.083 | 0.057 | 2.81 |
| 64 | 255 | 16448 | 0.155 | 0.115 | 3.14 |
| 100 | 327 | 36500 | 0.259 | 0.199 | 3.42 |
| 128 | 383 | 57472 | 0.370 | 0.282 | 3.97 |

## WebAssembly

Node 22.16.0, 64 addresses, median milliseconds before / after for eight alternating rounds after 24 warmups. Includes construction and result serialization. All outputs matched byte for byte. [Samples](local-phase-web.csv)

| Case | 16 wires | 20 wires |
|---|---:|---:|
| tilted | 0.1395 / 0.1231 | 0.0830 / 0.0807 |
| interleaved | 5.7244 / 0.0789 | 35.2885 / 0.0975 |
| spectator | 4.6295 / 0.0790 | 17.2846 / 0.0885 |
| zero | 1.0092 / 0.0717 | 13.4684 / 0.0834 |
| one | 1.0181 / 0.0724 | 13.6386 / 0.0831 |
| latejoin | 4.7693 / 0.0763 | 18.5209 / 0.0866 |
| hub | 4.7811 / 4.7741 | 18.3038 / 18.3819 |

## Grouped execution control

The shared phase helper also runs during full grouped evolution. The [separate schedule comparison](local-phase-schedule.csv) gives the following warm medians at 20 wires, in milliseconds before / after. Each build prepares the complete grouped state. All full export and shot checks matched. These timings exclude readout. Small differences include host variation.

| Case | 1 worker | 4 workers |
|---|---:|---:|
| phase-128 | 22.355 / 22.344 | 9.198 / 9.505 |
| phase-undo | 4.615 / 4.619 | 3.732 / 3.943 |
| phase-tilted | 22.350 / 22.350 | 9.092 / 9.292 |
| mixed | 98.995 / 98.939 | 36.685 / 37.873 |

The [reversed four-worker recheck](local-phase-reverse.csv) swaps the two binaries and restores their logical before / after labels in the saved data. At 20 wires, phase-128 took 9.233 / 9.483 ms, undo took 3.719 / 3.962 ms, tilted took 9.179 / 9.233 ms and mixed took 36.672 / 36.092 ms. The four-worker undo slowdown of about 6% persists in both samples. The one-worker time stays near 4.62 ms. The [follow-up profile](row-check.md) isolates the timing difference mostly to growth and improves the subsequent separation checks. Apply its baseline patch first to recover the implementation measured here.

## Verification and replay

393 native core tests passed. A 14-wire test checks all 16,384 amplitudes at 12 successive prefixes through interleaved preparation, fixed controls, global phase, a local H and subsequent joins. A separate test rejects a late H on a wire whose tiny initial component lacks a fixed-input certificate. The guarded scalar checks cover both orderings at 32, 64, 100 and 128 wires. Public query bytes matched across 24 cases at one, four and eight workers. The [grouped export check](local-phase-shots.csv) compares all amplitudes and 128 ordered shots at seed 53 for 18 new fixtures at one and four workers. The [H₂ regression](local-phase-h2.csv) matched all 371,712 trial amplitudes by digest and all 18 final energies at one, three and nine geometry workers. Clippy retained 18 previous warnings. Browser interaction and deployment were outside the test.

Apply the [baseline patch](local-phase-baseline.patch) to a separate copy. Follow [the previous replay](alternate-phase.md#verification-and-replay) with `--local` in place of `--alternate`, adding `--local` to the seeded export check as well. Run the guarded wide test before the candidate-only wide sweep. The baseline can attempt exponential allocations. Build terminal_h_accuracy.rs as for phase_query.rs and run without arguments at four workers. Use compare_schedule.py with `--phase --threads 1 4` and the two schedule binaries. For H₂ use [the trial driver](../chemistry-readout/layout-loads.md#accuracy-and-replay) with worker counts 1, 3 and 9.
