# Selected amplitudes through a diagonal section

December 5, 2026. The [phase scheduling experiment](phase-tail.md) found that a star prepared by single-wire Ry rotations expanded into a dense grouped factor during a public 64-address query. The same star prepared with H could use a Clifford-diagonal representation. The [new query method](../../../crates/quantsim_core/src/core/grouped/phase_batch.rs) evaluates the requested entries of each factor and a small set of additional entries that establish whether any wire could split. This avoids allocating a dense vector even when the phases are arbitrary and the product magnitudes differ across wires. Sampling, the editor and reusable full-state preparation still use their existing solvers.

The [subsequent cancellation experiment](alternate-phase.md) extends this first implementation with alternative verification columns. Apply its baseline patch first to reproduce the candidate measured here.

## Admission and cost

The [public batch API](../../../crates/quantsim_core/src/core/compact/amplitude.rs) validates and remaps the requested addresses, retaining caller order and duplicates. Within the Grouped or ProductOrGrouped compact plans on 9–128 wires, it tries the new method after the graph and Boolean path methods and before the local block planner. Successful calls report `AmplitudeBatchMethod::ProjectedPhase`. This adds a public enum variant. Downstream exhaustive matches on the method need a corresponding arm.

Preparation consists of complete columns of single-wire gates. From the first column containing a multi-wire gate through the requested source depth, all operations must be CZ, CCZ, ZPow, CZPow, CCZPow or CRz. Identity phases are skipped. Definite basis inputs touched by a nonidentity phase decline the new route because the ordinary solver can reduce its active operands. Spectators remain in their initial factors. Other gates, uncertain splits and oversized projections also decline. The original planner continues from the authored circuit. Its resource requirements still apply on fallback. The terminal permutation supported by the caller is already removed before this check.

For n wires and q requested addresses, each projected factor stores k = q + 1 + 3n complex entries. Initial factors need nk slots. Each join reuses the most recently appended participating buffer and releases the other participating buffers. The largest prospective dense component must have at least nine wires and more than nk slots. An 8 MiB cap applies to the initial complex factor arrays. It excludes the address list, decoded operations, result and other process memory. The address iterator is consumed after the size checks. The method has no independent 4,096-query cutoff. Peak projected storage is O(nk + g) including g decoded phases. The singleton preparation and phase scan are followed by O((n+g)k) arithmetic and metadata work, since k ≥ n and each phase touches at most three inputs. The method uses one thread and declines full exports when the dense vector is cheaper.

## Why the multiplication order is preserved

A diagonal update acts pointwise. A tensor product at one requested address depends only on its projection to the source factors. The projected arrays evaluate those entries for the requested addresses and for extra columns used to test separability. Each join takes participating factors in reverse append order and multiplies from complex one, matching the full grouped tensor operation, including its rounding and signed zeros. At a phase gate, selected addresses multiply by the same complex coefficient in authored order. The public output multiplies the final factors in append order, again starting from one. The weights are never combined into a single angle.

A split in the ordinary solver could change subsequent rounding. For each wire q, let m be the operand mask of its first nonidentity multi-wire phase and b the bit of q. Store the entries at 0, b, m XOR b and m. These are two columns of the two-row matrix that tests separation of q from its current component. The zero address is shared. At each multi-wire phase check every wire in the affected component using the [existing minor bound](split-minors.md#why-a-large-minor-rules-out-the-original-split). A sufficiently large determinant rules out the rounded product relationship that the original splitter requires. The first interaction gives an anchor inside the current component, which remains there as long as every previous test succeeded. By induction each projected join uses the same factors as the dense grouped execution. A failed witness returns control to the previous planner, including when another choice of columns could have proved entanglement. This is a conservative test. It introduces no truncation. The argument concerns the arithmetic of explicit grouped execution, under the same binary64 assumptions as the shared minor check. Other eligible solvers can use different numerical conventions.

## Public native queries

Ry(0.21 + 0.09j) on wire j, CZ edges of a star, then 128 seeded CZPow gates on arbitrary pairs. The H control uses H in place of Ry. Mix appends an H after the phases. Cancel repeats the first CZ after the star and before the 128 additional phases. Each public call starts afresh and includes validation, planning, evolution and lookup. For batches with at least two addresses the indices are evenly spaced from zero to the maximum. The single-address case queries zero. Timing excludes fixture construction and serialization. Four paired rounds alternating build and worker order. Each sample reports the first query and the median of four subsequent calls. Table entries are median warm milliseconds before / after. Peak RSS is the largest process peak for four configured workers. The projected path itself executes sequentially. The process serializes each result for verification and never separately prepares the full compact state. Apple M1 Max, release build. [Samples](projected-phase-final.csv) · [Driver](compare_projected_phase.py)

| Wires | Case | Addresses | Method after | 1 worker | 4 workers | 8 workers | Peak MiB at 4 |
|---:|---|---:|---|---:|---:|---:|---:|
| 12 | tilted | 64 | ProjectedPhase | 0.1138 / 0.0311 | 0.1236 / 0.0315 | 0.1263 / 0.0322 | 2.80 / 2.53 |
| 15 | tilted | 64 | ProjectedPhase | 3.5314 / 0.0313 | 3.5312 / 0.0309 | 3.5347 / 0.0306 | 4.67 / 2.56 |
| 16 | tilted | 64 | ProjectedPhase | 4.2425 / 0.0323 | 3.7747 / 0.0325 | 4.4478 / 0.0324 | 7.92 / 2.58 |
| 18 | tilted | 64 | ProjectedPhase | 8.0927 / 0.0347 | 5.2116 / 0.0345 | 6.1656 / 0.0352 | 16.22 / 2.59 |
| 20 | tilted | 64 | ProjectedPhase | 26.9673 / 0.0382 | 17.1436 / 0.0381 | 13.2011 / 0.0379 | 40.16 / 2.59 |
| 22 | tilted | 64 | ProjectedPhase | 135.2487 / 0.0411 | 76.4902 / 0.0424 | 58.0607 / 0.0417 | 134.34 / 2.59 |
| 16 | 128 | 64 | Compact | 0.0663 / 0.0681 | 0.0660 / 0.0686 | 0.0664 / 0.0668 | 2.73 / 2.70 |
| 16 | mix | 64 | Compact | 4.3285 / 4.3204 | 3.8634 / 3.8630 | 4.5976 / 4.5970 | 8.16 / 8.22 |
| 16 | cancel | 64 | Compact | 5.0409 / 5.0456 | 4.0449 / 4.0163 | 4.8330 / 4.7827 | 8.08 / 8.08 |
| 20 | tilted | 1 | ProjectedPhase | 26.7385 / 0.0311 | 16.2868 / 0.0312 | 13.0440 / 0.0309 | 38.20 / 2.53 |
| 20 | tilted | 512 | ProjectedPhase | 27.4352 / 0.0776 | 17.6970 / 0.0796 | 13.9282 / 0.0773 | 40.39 / 2.91 |
| 20 | tilted | 4096 | ProjectedPhase | 31.2150 / 0.4100 | 21.2244 / 0.4124 | 17.6012 / 0.4101 | 38.91 / 5.06 |
| 20 | tilted | 4097 | ProjectedPhase | 22.4939 / 0.4481 | 12.7900 / 0.4493 | 8.8652 / 0.4497 | 38.53 / 5.52 |

At 22 wires and four workers the projected arrays use 2,882 complex slots initially, against 4,194,304 slots in the final dense factor. Warm time falls from 76.49 ms to 42.4 μs and peak process RSS from 134.34 to 2.59 MiB. The measured gain includes avoiding a block planning attempt. At 20 wires both 4,096 and 4,097 addresses use projection. The H control at 16 wires retains its existing compact route. The late mixing and cancellation controls also retain their previous route and similar times. These comparisons cover eligible queries and controls on one host.

## Wider circuits

Same Ry star and 128 seeded phases, 64 addresses. One configured worker, first and warm milliseconds, process peak RSS in MiB. No dense baseline at these widths. A separate test evaluates the same 64 entries using a scalar star-specific product with the same prepared singleton values and phase coefficients. It covers the high bit at 128 wires, verifies the projection succeeds before issuing the public query, and compares all components bitwise. This independently checks the projected join arithmetic. It shares the one-wire preparation and gate coefficient implementation with Quantsim. [Measurements across worker counts](projected-phase-wide.csv)

| Wires | Gates | Initial projected slots | First ms | Warm ms | Peak MiB |
|---:|---:|---:|---:|---:|---:|
| 32 | 191 | 5152 | 0.084 | 0.055 | 2.66 |
| 64 | 255 | 16448 | 0.156 | 0.114 | 2.95 |
| 100 | 327 | 36500 | 0.265 | 0.200 | 3.28 |
| 128 | 383 | 57472 | 0.369 | 0.286 | 3.78 |

## WebAssembly

Public 64-address calls in Node, including fixture construction and result serialization. Median milliseconds before / after for eight alternating rounds after 24 warmups per case. Every result byte matches across builds. The H input at 16–20 wires uses the existing Clifford-diagonal route. The 16- and 18-wire H controls were about 20 μs slower in the candidate build. This comparison does not isolate runtime tiering or code layout effects. Browser UI interaction and deployment were outside the test. [Samples](projected-phase-web.csv)

| Wires | H preparation | Ry preparation |
|---:|---:|---:|
| 12 | 0.2207 / 0.1010 | 0.1788 / 0.0602 |
| 15 | 4.6049 / 0.0715 | 4.6048 / 0.0653 |
| 16 | 0.1040 / 0.1237 | 5.6713 / 0.0692 |
| 18 | 0.1025 / 0.1258 | 11.0714 / 0.0735 |
| 20 | 0.0976 / 0.1016 | 35.1899 / 0.0831 |

## Verification and replay

All 388 native core tests passed. New tests compare all 65,536 amplitudes of a complex 16-wire circuit with multiple components, a three-factor join and a spectator in reversed 256-address batches. They check terminal permutation remapping, repeated addresses, a tiny phase, cancellation, a fixed control, a later H, width and storage limits, invalid addresses and the scalar wide reference. All requested amplitude bytes matched the pre-change public build on the native comparison through 22 wires. The [grouped regression](projected-phase-sampling.csv) compares full exports for the 16 new phase sequences and existing controls, including identical seeded shots at one and four workers. The [H₂ control](projected-phase-h2.csv) reproduces 371,712 trial amplitudes and 18 energies at one, three and nine geometry workers. Clippy retained 18 previous warnings.

Apply the [baseline patch](projected-phase-baseline.patch) in a separate copy. Build [phase_query.rs](phase_query.rs) in each as described in [the scheduling replay](schedule.md#verification-and-replay). Pass the two binary paths to compare_projected_phase.py. For the wide run, first confirm the guarded test wide_star_matches_independent_scalar_ordered_product passes in the candidate. Then pass `--wide` and the candidate path to the driver. The old build can attempt exponential allocation on those inputs. For the portable check use [wasm_phase_query.rs](wasm_phase_query.rs) in the WebAssembly build command and pass both module paths to [compare_phase_query_web.cjs](compare_phase_query_web.cjs). For the seeded regression use compare_schedule.py with `--phase --threads 1 4`.
