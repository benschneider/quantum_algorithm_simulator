# Which internal bits still interact once the output is known?

2026-12-05 · Follow-up to the [disconnected circuit crossover](CROSSOVER.md). Quantsim now tries a bounded factorization of its conditional path sum. The result applies to a connected circuit when the internal sums separate after fixing the requested output. It is an implementation of distributivity and binary linear algebra. No new mathematical identity is claimed.

## From one large sum to a product of small sums

Each factor depends on parities of output and internal bits. Connect internal bits that occur together in a factor after the input constraints have been eliminated. For fixed output y the amplitude is a common factor times a product over the connected components. For each component sum its own product of factors over its internal bits. Expanding the product of sums visits every joint assignment exactly once. Output-only factors can multiply the final result. An internal bit that appears in no factor contributes a factor of two. The original compatibility equations still determine exact zeros. Arithmetic is complex binary64 with no truncation of small values.

A component may depend on many physical output wires through a few parity forms. Reduce the output parts of its forms to a basis over GF(2). Every factor in the component has the same value for two outputs with the same basis parities, for each assignment of internal bits. In reduced row echelon form the pivot columns form the identity matrix. Assigning the pivot bits and clearing other bits therefore gives one representative per parity pattern. Sum over the component's internal bits at each representative and store the complex result. Fold in output-only factors whose forms are in the same span. Other output-only factors use the existing parity tables. The final query multiplies table entries. A low-rank single component can benefit too.

For component j with dⱼ independent output parities and bⱼ internal bits, precomputation visits Σⱼ 2^(dⱼ+bⱼ) assignments, with individual table sizes 2^dⱼ. This counts assignments before accounting for factor evaluation. The previous direct sum enumerates 2^(Σⱼ bⱼ) internal assignments per compatible output. Terms that couple the components can make the product decomposition unavailable. A controlled phase after local mixing depends only on the outputs. Moving it before mixing can couple the two predecessor bits instead.

## Limits and integration

The batch planner still respects earlier specialized routes and the limit of 16 introduced variables in a 64-bit combined word. Try factorization with at least two free bits and 512–1,048,576 requests. Each component must have at most six internal bits and eight independent output parities. Preparation is limited to 32,768 assignments and four times the requested batch size. The final table list is limited to 256 tables. Preparation also uses temporary local tables. If the layout fails, the earlier path evaluator retains its global six-free-bit limit. Cases with more than six free bits only proceed here if all local bounds pass. The existing repeat probe keeps its earlier route when it detects repeats and the global free-bit count is at most six. This shortcut can miss profitable cases when there are still many distinct requests.

The [first prototype](factor_screen.csv) directly evaluated the factored tables and improved the [disconnected stress cases](factor_stress.csv). It regressed by up to about fivefold on [repeated queries](factor_compatibility.csv) by bypassing filtering and grouping. We integrated the tables into the existing evaluator, then checked [the same screen](merged_screen.csv) and [repeat controls](merged_compatibility.csv). Building tables for a small distinct set still had a cost. We fixed the repeat guard before running the final bridge panel. In the [final repeat controls](factor_final_compatibility.csv), 14 cells switched, with a minimum previous/current ratio of 0.989. This is a reused development panel. Sampling and snapshots remain unchanged.

## Move one bridge across the mixing gates

The [fresh panel](factor_confirm.csv) uses local circuits of independent rotations and 48 affine and phase operations per group, followed by H and Ry on two wires per group. The two connected variants have the same gates. Move a chain of controlled phases joining the groups from before to after the mixing layer. Both then apply the same 3w CNOTs and a final phase. The disconnected control omits the links and the scramble. Query unique random addresses. Medians below aggregate the three per-seed medians, with three interleaved fresh processes per version per seed. Qulacs supplies the full reference vectors.

| Wires | Groups | Phase placement | Queries | Previous ms | Current ms | Peak RSS MiB, previous / current |
|---:|---:|---|---:|---:|---:|---:|
| 18 | 3 | After mixing | 65,536 | 7.795 | 0.913 | 13.19 / 8.00 |
| 18 | 3 | Before mixing | 65,536 | 8.075 | 8.249 | 13.19 / 13.14 |
| 20 | 5 | Disconnected | 65,536 | 2.053 | 0.991 | 8.09 / 8.05 |
| 20 | 5 | After mixing | 65,536 | 18.289 | 1.104 | 25.22 / 8.08 |
| 20 | 5 | Before mixing | 65,536 | 21.237 | 21.384 | 25.30 / 25.36 |

All 72 disconnected and after-mixing cells switched to factored lookup. The 36 before-mixing cells retained their routes. Of the 72, 70 improved, with a median speed ratio of 3.59×. Both losses were 512-query disconnected cases with five groups, reaching an 11% slowdown. The largest absolute complex error on the new route was 9.72 × 10⁻¹⁷ or less. Cases are synthetic with three seeds. The [original stress panel](factor_final_stress.csv) improved in all 32 changed cells against the previous selector. A [direct comparison to the grouped fallback](factor_grouped.csv) had one loss among those 32. On disconnected 16-wire circuits with 8,192 requests, grouped took 0.681 ms versus 0.280 ms for the new path, with 3.63 and 3.91 MiB respectively. At 14 wires and 2,048 requests the times were 0.211 and 0.184 ms. A 14-wire case with 3,072 requests on seed 1242 favored grouped.

## Wider circuits with a structured reference

The [wide panel](factor_wide.csv) prepares six-wire groups, then connects and scrambles them after the mixing layer. The independent oracle evolves a full six-wire Qulacs state for each group, draws local addresses, multiplies local amplitudes and propagates each address and phase forward through the suffix. Half the requests sample the local probabilities and half are uniform. At 12 and 18 wires the oracle also checks against a complete Qulacs state. The larger widths use the local oracle alone. Every tested amplitude was nonzero. Relative L2 is the norm of the error vector divided by the norm of the reference batch. Times and RSS are medians over two seeds and three runs. The earlier solver was not timed at the wider widths.

| Wires | Gates | Queries | Current ms | Peak RSS MiB | Largest relative L2 |
|---:|---:|---:|---:|---:|---:|
| 18 | 225 | 65,536 | 0.925 | 7.99 | 8.18 × 10⁻¹⁶ |
| 24 | 300 | 65,536 | 1.082 | 8.80 | 8.55 × 10⁻¹⁶ |
| 36 | 450 | 65,536 | 1.478 | 9.13 | 1.12 × 10⁻¹⁵ |
| 48 | 600 | 65,536 | 2.136 | 9.51 | 1.71 × 10⁻¹⁵ |

At 48 wires the 16 internal bits split into eight pairs. Each local output span has rank at most six, even after scrambling. Preparation therefore needs at most 8 × 2⁸ assignments. The 12-wire mixture triggered the repeat guard and retained Compact, with relative L2 up to 4.44 × 10⁻⁸. This shows a limitation of the guard. The benchmark concerns selected amplitudes and makes no full-vector or sampling claim at 48 wires.

## Verification and reproduction

The native release suite passed 591 tests including documentation tests with quadratic-stabilizer-index enabled, and the WebAssembly library compiled. Focused checks include duality of pivot representatives and parity rows, rank limits, nine internal bits that split into three groups after output scrambling, full-vector comparison with forward evolution, duplicate queries and a genuinely coupling bridge. The old distinct-count budget test now directly exercises the unfactored evaluator, since the public planner can solve its example using local tables. No dedicated sampling rerun or browser timing was made.

Use the environment and worker build procedure in [CROSSOVER.md](CROSSOVER.md). Apply disable_factor.patch to a disposable copy for OLD. Apply separate_factor.patch or merged_factor.patch to separate current copies for FIRST and MERGED. NEW uses the unmodified sources. FORCE is the previous instrumented worker. SKIP is a shell wrapper that sets QS_PATH_POLICY=skip when executing FORCE. The timing boundary includes planning and retrieval and excludes loading, startup and serialization. Peak RSS includes loading.

```sh
python factor_panel.py "$OLD" "$FIRST" screen > factor_screen.csv
python factor_panel.py "$OLD" "$MERGED" screen > merged_screen.csv
python factor_panel.py "$OLD" "$NEW" confirm > factor_confirm.csv
python compatibility.py "$OLD" "$FIRST" final > factor_compatibility.csv
python compatibility.py "$OLD" "$MERGED" final > merged_compatibility.csv
python compatibility.py "$OLD" "$NEW" final > factor_final_compatibility.csv
python crossover.py "$FORCE" stress "$OLD" "$FIRST" > factor_stress.csv
python crossover.py "$FORCE" stress "$OLD" "$NEW" > factor_final_stress.csv
python crossover.py "$FORCE" stress "$SKIP" "$NEW" > factor_grouped.csv
python factor_wide.py "$NEW" > factor_wide.csv
python validate_factor.py
python summarize_factor.py factor_confirm.csv
```

The [separator experiment](SEPARATOR.md) extends this method to coupled internal sums. To reproduce this earlier panel, first apply disable_partial.patch in all disposable copies.
