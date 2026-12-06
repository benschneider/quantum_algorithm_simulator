# Which bits must be present together?

2026-12-05 · Follow-up to the [per-step admission experiment](ADMISSION.md). Think of a table as a calculation that needs a particular set of bits. Once a bit has made its last contribution, we can sum it out. Every additional bit needed simultaneously doubles the number of products at that step. A better order can move the same calculation under the budget without changing any terms in the sum.

## Search over bits

There are at most six remaining bits and up to 32 varying tables. Choose the order in which to introduce bits. As soon as all the bits needed by a table have been introduced, consume it. Break ties in the original table order. For a given set of introduced bits, the tables already consumed are precisely those whose dependencies are contained in the set. The planner can therefore compare all introduction orders using at most 64 subsets and 192 transitions. For each transition it charges the actual products of each newly ready table. It finds the least total among these orders subject to the per-step ceiling. The search costs O(r 2ʳ t) for r bits and t tables. It reuses the existing contraction kernel and scratch limit.

**Why this suffices for peak feasibility.** Take any feasible sequence of tables and mark the first and last use of each bit. A step requires all bits whose intervals cover the step, including both endpoints. Introduce bits in first-use order, breaking ties arbitrarily. Each table now runs at the latest first-use time of its bits. This is at or before its original time. Each use remains inside the bit's original interval. Within a tie, every bit needed or carried by a step was present at the original time. Thus the largest step cannot grow. Conversely each eager sequence is itself a valid linear table sequence. Searching introductions therefore finds a sequence under a given peak bound whenever any linear sequence for those scopes meets it. The result concerns table scope and order. The independent filter on total products may still reject a layout. Minimizing total products over all possible table orders is a different objective.

This is an application of pathwidth. Connect bits appearing together in a table. The live sets form bags in a path decomposition of this graph. Every edge belongs to a bag and each bit occupies a contiguous interval of bags. Conversely each table forms a clique, and pairwise intersecting intervals on a line have a common point. A decomposition therefore has a bag for each table. Evaluate tables in bag order and the peak number of bits is bounded by the largest bag size. For a nonempty set of varying tables on the bits that occur, the minimum peak product count is two raised to the power of pathwidth plus one in the exponent. See [Kinnersley on vertex separation and pathwidth](https://www.sciencedirect.com/science/article/abs/pii/002001909290234M). This is a property of the residual tables for one packing, with a linear contraction. It is not a lower bound for every possible simulation algorithm.

**Policy.** When the flat count already fits, retain the existing greedy planner. Above it, try a dry run of compact packing if the effective address count is known. Keep this packing if the bit search meets the step ceiling and halves total products compared with flat enumeration. Otherwise use the earlier packing rule. For the selected layout, compare the feasible greedy and bit orders by product count. Complex products and sums are reordered in floating point. The evaluator applies no truncation. No graph names or seeds enter the policy.

## Measurements

The [reused panel](ready_retry.csv) covers 32, 40 and 48 wires with eight groups, ladders and rings, four seeds and 16,384 or 65,536 addresses. The [fresh panel](ready_introduce.csv) covers 32 and 48 wires, three held-out seeds (1491–1493), the same batch sizes, ladders, rings, rings with two chords and random ten-edge graphs. Each panel contains 48 cells. The separate production builds were interleaved across five fresh processes per timed cell. The old build stops at one reused cell before the guarded fallback. The new build admits all 96. Both builds already admit the whole fresh panel. The twelve cliques from ADMISSION.md are outside these panels. There is no claim about them here.

The new build returned the previously declined 48-wire ladder (seed 1471, 65,536 addresses) in 11.60 ms at 9.19 MiB median peak RSS. It reduced the planned products per address from 188 to 112. Its former route has no timing. The [same-worker comparison with four smaller batches](ready_chunks.csv) improved from 4/12 wins in the preceding experiment to 9/12 on the same twelve cells. The median four-call/single-call ratio is 1.13×, range 0.954–2.17×. The three remaining losses are rings with seed 1471. The comparison uses seven interleaved repetitions and includes planning for each call. The ratio is a comparison with the workaround, independent of which version initially declined.

## Isolate the policy in one executable

Timing shifted by about 5% even for unchanged schedules in the separate builds. We repeated both panels with a disposable worker that can disable the bit search, restoring the earlier packing and greedy schedule. Both policies run the same machine code and perform the same switch check when the search is invoked. The switch is absent from the library. Layout diagnostics still use separate untimed workers. Five interleaved fresh processes per timed cell. Ratios divide the previous median time by the current median within a cell, then take the median across cells. Above one favors the new planner.

| Same-executable comparison | [Reused](ready_same_retry.csv) | [Fresh](ready_same_introduce.csv) |
|---|---:|---:|
| Batches served before fallback, previous → current | 47 → 48 of 48 | 48 → 48 of 48 |
| Matched batches above the flat allowance | 13 | 12 |
| Median ratio on these batches | 1.099× | 1.048× |
| Range on these batches | 0.962–1.867× | 0.977–1.351× |
| Lower median time | 11 of 13 | 11 of 12 |
| Changed recorded schedule metrics, median ratio | 11 cells, 1.102× | 7 cells, 1.134× |
| Controls within the flat allowance, median ratio | 34 cells, 0.994× | 36 cells, 1.001× |

A changed metric means a different product count, maximum lane count or flat product count. This is a descriptive subset. Identical metrics can hide different orders. The largest reused gain was the 40-wire ladder with seed 1472, 13.40 → 7.18 ms. The largest fresh gain was the 32-wire chorded ring with seed 1493, 9.31 → 6.89 ms. The recovered ladder took 11.75 ms at 9.25 MiB in this repeat. There is no previous single-call runtime for that cell. Peak process RSS stayed below 9.38 MiB on all newly planned oversized batches in the repeat. Five repetitions on one machine and three fresh seeds do not establish a general speedup.

Every returned value was compared with the [independent bridge sum](FRONTIER.md) over local Qulacs states. Across the oversized cells in both same-executable panels, maximum absolute error was below 2.38 × 10⁻¹⁸, relative batch L2 below 1.41 × 10⁻¹⁵ and maximum relative error on nonzero amplitudes below 8.94 × 10⁻¹³. The native tests check the peak against exhaustive table-subset searches on 512 small instances, verify the reported total against bit intervals and exercise the 32-table boundary. The full release core suite passed 598 tests including doctests. The WebAssembly library compiled. The separate calibration suites ran 67 assertions under Node. This checkpoint has no browser timing or dedicated sampling comparison for the planner.

## Reproduce and resume

Follow [ADMISSION.md](ADMISSION.md) for dependencies, timing scope and build commands. Build NEW and NT from this checkout. Apply disable_ready.patch in a disposable copy before building OLD and OT, or before following the earlier admission instructions. Use absolute paths and the same single-thread numerical libraries. ABL is a disposable output directory.

```sh
python build_ready_ablation.py "$ABL"
for panel in retry introduce; do
  python frontier_panel.py "$OLD" "$NEW" "$OT" "$NT" "$panel" > "ready_$panel.csv"
  python frontier_panel.py "$ABL/old" "$ABL/new" "$OT" "$NT" "$panel" > "ready_same_$panel.csv"
done
python admission_chunks.py "$NEW" > ready_chunks.csv
python summarize_ready.py
python ready_bucket_screen.py
```

One open question is how to order tables that become ready together. The [offline screen](ready_bucket_screen.py) reuses fixed scopes with known optima. On 36 separated layouts with a feasible capped optimum, processing wider scopes first reduced the mean product count relative to the optimum from 1.247 to 1.004. This is an arithmetic estimate on reused data only. The production tie rule remains source order. A future check should measure time including planning and projection on held-out layouts.
