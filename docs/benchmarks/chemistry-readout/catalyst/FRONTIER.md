# Sum a bridge bit at its last use

2026-12-05 · Follow-up to [partial summation](SEPARATOR.md). The previous evaluator prepared local tables, then enumerated all assignments of the remaining internal bits for each requested amplitude. The new evaluator can sum a bit as soon as its last table has been multiplied. It derives the order from the tables without a circuit family label. [Markov and Shi](https://arxiv.org/abs/quant-ph/0511069) describe the connection between contraction complexity and graph width. Here the graph comes from compiled parity tables after eliminating local variables.

## Invariant and implementation

For a fixed output address, maintain the product of processed tables summed over variables that appear nowhere in the unprocessed tables. The remaining arguments of this intermediate are the bits used on both sides of the current cut. To advance, multiply by the next table and sum every bit that has reached its last use. The future factors are independent of those bits, so distributivity preserves the joint sum. At the end the intermediate is a scalar. Variables absent from every table contribute their multiplicity, two per bit. The common output factor remains outside the sum. The calculation preserves complex phases and can change binary64 rounding.

Each table key is linear in the residual bits. The contribution of a single bit determines whether it occurs in the key. Select the next table greedily by smallest resulting frontier, then smallest union of the old frontier and table variables, then table position. For each assignment of the new frontier, compile the input lane and table offset for every product in its sum. Across a chunk of output addresses, the evaluator projects each address once per table and XORs its key with the precomputed offset. Store values contiguously across addresses for each lane. Two alternating buffers together hold at most 16,384 complex intermediate weights, plus the common weights, addresses, keys, tables and result. A lane is one assignment of the bits shared between processed and future factors.

Try this within the existing partial solver with at least 256 costed outputs, at least four residual assignments and 2–32 varying tables. Use the order only when its total products per output are at most half the flat count. The flat count is the number of varying tables times the joint residual assignment count. The planned count is the sum over steps of two raised to the size of the union at that step. The product metric excludes output-only factors, projections and additions. The public method name and earlier admission budgets remain unchanged. The greedy order can miss a better order. There is no chain recognizer.

## Reused chain and rejected packing experiment

On the [original chain](frontier_chain.csv) the 48-wire, 600-gate case has sixteen introduced bits, four retained bits and ten varying tables. At 65,536 queries, the new ordering reduced 160 products per output to 34, with a largest intermediate of four values. Median time fell from 13.155 to 4.533 ms and peak RSS from 9.13 to 9.08 MiB. At 36 wires it reduced 56 products to 24, with time falling from 5.397 to 3.276 ms. The 18- and 24-wire circuits retained enumeration. These are medians of per-seed medians for seeds 1411–1412 and five fresh processes per version. The reference is the two-state physical chain recurrence from SEPARATOR.md.

On the [topology screen](frontier_screen.csv), all 29 cases using contraction improved, with median gain 1.87×. We also tried packing factors with different residual dependencies into separate tables. This reduced the 48-wire chain frontier from four to two values and the product count from 34 to 32. It increased the varying table count from ten to thirteen, requiring additional address projections. On the [chain comparison](pack_chain.csv) six of eight active cases slowed. On the [topology comparison](pack_screen.csv) sixteen of 29 slowed, with a worst ratio of 0.454×. We dropped that change. Frontier width alone is insufficient to predict runtime.

## Fresh topology panel

The [confirmation](frontier_confirm.csv) crosses four width/group-size combinations, six connection patterns, seeds 1451–1452 and two query counts. We permute group labels and vary the bridge phases. All connections precede local mixing and an affine output scramble. Queries are unique random addresses. The timed versions are interleaved across five fresh processes per cell. A separate diagnostic records the layout and stops before the fallback above 20 wires. Both versions stopped on the same three of 96 cells. They have no runtime or numerical comparison. Among the other 93, the new contraction activated in 43 and improved every per-seed median, with median speed ratio 1.76× and minimum 1.19×. The remaining 50 had a median ratio of 1.000×, with a worst individual ratio of 0.798×. These are synthetic fixtures with few seeds. The [reused smaller panel](frontier_transfer.csv) retained all 144 public method choices.

| Links at 48 wires | Previous ms | Current ms | Peak RSS MiB, previous / current |
|---|---:|---:|---:|
| Shuffled chain | 13.268 | 5.626 | 9.16 / 9.09 |
| Ring | 13.343 | 6.308 | 9.10 / 8.95 |
| Tree | 6.953 | 4.107 | 9.15 / 9.06 |
| Disjoint pairs | 13.240 | 4.261 | 9.11 / 9.07 |
| Star | 3.354 | 3.321 | 9.40 / 9.32 |
| Ladder | Declined | Declined | — |

The table shows 65,536 requests and medians of per-seed medians. The star has one retained bit, so it keeps the two-assignment evaluator. Both 48-wire ladder cases retain six bits and exceed the existing allowance at this batch size. The third refusal is a 32-wire ladder retaining five bits. The 4,096-query ladder cases run successfully. For the two 48-wire ladders the greedy schedules need 188 and 204 products per output, versus 704 under flat enumeration, with 32 intermediate values. The legacy cap considers the 64 residual assignments before a schedule is built. An exact order search on the small number of tables would help distinguish ordering cost from inherent coupling before changing admission.

## Oracle and reproduction

The [independent reference](frontier_oracle.py) evolves each local group with Qulacs. Its local Ry commutes with the connecting phases because they act on a different wire. Split the physical bridge ports into two halves. For each query form two vectors of local amplitudes over port assignments, including the signs from the final Hadamards. Multiply the vectors through a matrix containing the phases of every bridge assignment and apply the Hadamard normalization. This sums all port assignments without the native residual tables or order. The final scramble and phase are applied forward to the address and amplitude. At widths up to 18 the reference is checked against a full Qulacs state. Larger widths use local Qulacs states and the explicit port sum. Every timed amplitude is checked. Among the 43 newly contracted fresh cases the maximum absolute error was 6.14 × 10⁻¹⁸ or less, relative batch L2 at most 2.51 × 10⁻¹⁵ and largest individual relative error at most 1.81 × 10⁻¹². No full state or shot generation is claimed at 48 wires.

Follow [the separator build instructions](SEPARATOR.md). Apply disable_frontier.patch in a disposable copy to build OLD and its build_trace.py diagnostic OT. Build NEW from current sources and its build_frontier_trace.py diagnostic NT. For the rejected packing build PACK and PT from a copy with pack_scopes.patch. All variables refer to absolute worker paths. Times include planning and retrieval, excluding startup, loading and serialization. Peak RSS covers the worker process. Diagnostics run before timing. The native worker is a release build on macOS arm64 with the same numerical library thread settings as in the preceding panels.

```sh
for panel in chain screen confirm; do
  python frontier_panel.py "$OLD" "$NEW" "$OT" "$NT" "$panel" > "frontier_$panel.csv"
done
for panel in chain screen; do
  python frontier_panel.py "$NEW" "$PACK" "$NT" "$PT" "$panel" > "pack_$panel.csv"
done
python separator_panel.py "$OLD" "$NEW" confirm > frontier_transfer.csv
python validate_frontier.py
python summarize_frontier.py frontier_confirm.csv
```

The native release suite passed 595 tests with quadratic-stabilizer-index enabled, including documentation tests. The WebAssembly library compiled. Focused tests compare frontier contraction with an explicit joint sum for shuffled paths, rings, stars, disjoint factors, unused variables and ternary factors with complex weights. They cover both projection kernels, buffer reuse and cases where the schedule should decline. Sampling and snapshots were unchanged. No dedicated shot comparison or browser timing was run.

[Follow-up on the three declined batches and the per-step work bound](ADMISSION.md).
