# How much work does the largest contraction step require?

2026-12-05 · Follow-up to [frontier contraction](FRONTIER.md). These are synthetic amplitude requests. They measure the simulator, with no inference about catalyst performance.

A batch used to be charged for every joint assignment of the remaining binary variables at every table. Some variables can be summed out early. Charge a compiled contraction for the largest number of products it actually evaluates at any one table, multiplied by the number of compatible requests after any grouping. The ceiling stays at 1,048,576 products **per step**. The total can exceed that number across steps. Without a contraction the original joint count applies. Preparation, scratch space, the comparison with grouped evolution and the requirement to halve total products against enumeration remain in place.

Packing unrelated variables together can make a single table too wide for any order. Only when the known request count exceeds the old ceiling do we separate terms by the residual variables they touch. This condition excludes cases with address filtering or deduplication, where the effective count is only known later. Earlier accepted batches retain their packing. The rule uses no circuit names. Splitting increases the number of table lookups, which can cost time.

## Ordering versus packing

The [offline search](order_oracle.py) minimizes the total products for a linear table sequence under a peak constraint. At a cut the active bits are the intersection of the union of prior scopes with the union of future scopes. Adding a table costs two to the power of the number of bits in the union of its scope and the active set. Memoize by visited subset. Identical scopes can be grouped for this objective. Moving all copies to the cheapest occurrence leaves the other scopes' intervals unchanged and can only shorten the intervals of bits in the copies. Charge the chosen step once per copy. The script compares grouped and ungrouped cost and peak on 200 small random problems. It limits the search to 16 distinct scopes. The lane count describes one selected order. No search runs in the library.

On the 32-wire ladder with seed 1452, the [original packing](order_oracle.csv) admits a schedule with peak 16 and total 68. On both 48-wire ladders with seeds 1451–1452 one table already spans all six residual bits, requiring 64 products. The [separated packing](order_pack.csv) admits an order with peak eight and total 88 on both. At 65,536 queries the maximum acceptable peak is sixteen. The production greedy order suffices on both. On fresh 48-wire seed 1471 it misses an order with peak eight and total 88. This is a concrete target for a bounded order search. The optimum here is for a fixed table layout and product metric.

## Coverage and runtime

The [reused panel](admission_confirm.csv) improves from 93/96 to 96/96 batches served before the guarded fallback. The [fresh panel](admission_limits.csv) crosses 32, 40 and 48 wires, two new seeds, four link patterns and two batch sizes. Coverage improves from 26/48 to 35/48. All twelve cliques and one ladder still decline. A diagnostic stops before fallback above 20 wires. Declines have no timing and imply nothing about whether the full simulator could finish. All 119 previously admitted cells retain their method and recorded frontier metrics. Median old/new runtime ratios on these cells are 0.997 and 1.012 by panel, with individual ratios from 0.832 to 1.131 across both. Five interleaved fresh processes per timed cell.

For the twelve gained cells we compared a single public call with four calls of 16,384 addresses in the same process using the same build. The smaller calls fit the original allowance and retain its packing. Both modes collect all 65,536 results. The [paired measurements](admission_chunks.csv) include all planning and retrieval, excluding input loading, process startup and serialization. Peak RSS covers the full worker. Seven randomized process repetitions per mode. Entries below are medians.

| Wires | Links | Seed | Four calls ms | One call ms | Four calls MiB | One call MiB |
|---:|---|---:|---:|---:|---:|---:|
| 32 | ladder | 1452 | 7.51 | 7.26 | 8.39 | 8.70 |
| 32 | ladder | 1472 | 11.01 | 13.63 | 8.34 | 8.81 |
| 32 | ring | 1471 | 8.20 | 8.92 | 8.31 | 8.83 |
| 32 | ring | 1472 | 7.86 | 8.98 | 8.81 | 8.86 |
| 40 | ladder | 1472 | 11.35 | 14.04 | 8.98 | 9.02 |
| 40 | ring | 1471 | 8.85 | 9.47 | 8.92 | 9.03 |
| 40 | ring | 1472 | 8.04 | 9.40 | 8.55 | 9.05 |
| 48 | ladder | 1451 | 18.49 | 12.25 | 9.05 | 9.27 |
| 48 | ladder | 1452 | 19.44 | 9.66 | 9.03 | 9.31 |
| 48 | ladder | 1472 | 22.04 | 9.54 | 8.61 | 9.31 |
| 48 | ring | 1471 | 9.01 | 9.67 | 9.12 | 9.23 |
| 48 | ring | 1472 | 8.40 | 9.73 | 8.70 | 9.20 |

One call wins four of twelve comparisons, including all three 48-wire ladders. Four calls win all six rings. The improvement is in coverage with workload-dependent speed. A promising follow-up is to consider the original packing first if its schedule fits, and only split when necessary. The maximum observed single-call RSS in these comparisons was 9.36 MiB. Every amplitude was checked against the local Qulacs states and independent bridge sum described in FRONTIER.md. For single calls in the twelve gained cells the largest absolute difference was below 2.48 × 10⁻¹⁸, relative batch L2 below 1.41 × 10⁻¹⁵ and largest relative error on a nonzero amplitude below 7.64 × 10⁻¹³. The oracle avoids constructing a full wide state.

## Reproduction

Follow the worker build instructions in [SEPARATOR.md](SEPARATOR.md). Build NEW with build_circuit.py and NT with build_order_trace.py. In a disposable checkout apply disable_admission.patch to reproduce the previous source. From that checkout build OLD and OT with the same scripts and PT with build_order_trace.py followed by its output directory and the argument pack. For older experiments in FRONTIER.md first apply disable_admission.patch. Set the variables below to absolute worker paths. Use the Qulacs Python environment and single-thread numerical libraries on macOS arm64.

```sh
python order_oracle.py "$OT" > order_oracle.csv
python order_oracle.py "$PT" > order_pack.csv
for panel in confirm limits; do
  python frontier_panel.py "$OLD" "$NEW" "$OT" "$NT" "$panel" > "admission_$panel.csv"
done
python admission_chunks.py "$NEW" > admission_chunks.csv
python summarize_admission.py
```

The release core suite passed 596 tests including doctests with quadratic-stabilizer-index. The new test exercises equality at the per-step bound, one request over it and a coupled layout without a valid contraction. The WebAssembly library compiled. Sampling and snapshots were untouched. No dedicated seeded shot comparison or browser timing was run.

[Follow-up on the bit-order search, the remaining ladder and same-executable timings](READY.md).
