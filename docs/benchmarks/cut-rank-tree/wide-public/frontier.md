# Graph-phase readout across narrow separators

December 4, 2026. The public tree solver completed 60 of 66 single-worker circuit and layout cases under a 256 MiB guard, up from 29. On the 26 cases from the previous sweep it completed all 26, up from 25. The earlier eleven-wire cycle that hit the guard took 0.556 ms and 3.25 MiB for six amplitudes. [All 660 measurements](frontier.csv) · [Previous sweep](README.md#small-residuals-inside-a-larger-tree)

Inside a region that cannot split further into disjoint or fully joined groups, the solver can keep only the assigned vertices that touch a future vertex. Each stored boundary assignment carries its even and odd total-parity sums. The build measured here limited each layer to five boundary vertices and 32 assignments. The subsequent build admits layers by estimated working memory. [Updated sweep](adaptive-frontier.md) An inferred order, the number of boundary assignments encountered, and the batch size determine whether the transfer is admitted. Beyond 126 residual vertices, partial sums use arbitrary-precision integers. In a dense region the planner can examine the complementary graph. Each newly selected bit adds the complete-graph sign determined by the previous selected parity. This admits both a sufficiently narrow grid and its dense complement. [Transfer implementation](../../../../crates/quantsim_core/src/core/compact/cut_tree/frontier.rs)

## Matched public lookups

The table gives medians of five paired fresh processes per build on Apple M1 Max. Every row here uses shuffled physical wires. The timer covers selection and all six returned amplitudes after reading the authored circuit. Peak process RSS includes loading. Prospective guard stops can occur below 256 MiB. The CSV includes the unshuffled programs, process peaks including guard stops, input gate counts and returned-byte digests. [Fixture and independent references](frontier_trials.py)

| Authored graph | Register wires | Previous ms | New ms | New peak MiB |
|---|---:|---:|---:|---:|
| Prior eleven-cycle joined to exterior | 160 | RSS guard | 0.556 | 3.25 |
| 96-cycle joined to exterior | 160 | RSS guard | 0.594 | 3.78 |
| 64-vertex path joined to exterior | 160 | RSS guard | 0.677 | 3.80 |
| 48-vertex branched tree joined to exterior | 160 | Heap guard | 0.659 | 3.70 |
| 5 × 10 grid joined to exterior | 160 | Heap guard | 0.746 | 3.77 |
| Complement of that grid, joined to exterior | 160 | RSS guard | 0.785 | 3.89 |
| Cycle on every wire | 512 | RSS guard | 3.928 | 3.59 |
| Cycle on every wire | 1,024 | RSS guard | 8.217 | 4.31 |
| Cycle on every wire | 2,048 | RSS guard | 18.166 | 5.81 |
| Two hubs and 14 leaves, one edge removed | 160 | 6.741 | 0.070 | 2.58 |
| Seeded dense 17-vertex core, two exterior wires, remaining wires idle | 160 | 86.022 | 83.873 | 19.09 |
| Previously admitted 2,048-wire star | 2,048 | 1.900 | 1.886 | 5.05 |

Both orders of the 6 × 10 grid, its complement, and the 64-vertex random core still hit the guard. The random 17-vertex core remained on ordinary compact evolution. The 160-wire cases with a joined exterior connect every core vertex to every exterior vertex. For the full-register cycles all wires are active and receive an odd multiple of a π/4 phase. The 2,048-wire ring contains 14,332 gates. These measurements cover indexed amplitudes and their operating range.

## Verification and replay

Each new graph is tested in logical and shuffled order. Shuffling applies the same permutation to every gate and requested address. An independent linear transfer in known logical order checks six query positions, including a duplicate, by carrying exact integer phase numerators. It combines assignments with the same pending CZ sign on later wires. The reference includes pinned outputs when only a subset receives a final H. The large random negative has guard stops in both builds and no numerical reference. The archived graphs reuse their existing independent evaluators.

All successful new cases returned byte-identical outputs across the two physical orders. The largest relative complex error of a tree result was 5.67 × 10⁻¹⁶. The six sampled amplitudes on the 2,048-wire ring had magnitudes from 1.01 × 10⁻³⁰⁹ to 9.08 × 10⁻³⁰⁹. The largest absolute difference there was one minimum binary64 spacing (about 4.94 × 10⁻³²⁴). All previously completed archive cases retained their returned amplitude bytes.

Build the guarded worker using the instructions in [the previous benchmark](README.md#replay) against snapshots immediately before and after adding the separator transfers. The timing workers have SHA-256 digests `ecb0f4d309982c7560cda800b2554467d90b6b74b131b5d3a270e4f3916851f9` and `ded6fc915ea597e396fe73d3bb0aa75aa032d3099a90a838ed735e3c9aa6a9a8`, respectively.

A separate one-trial replay against the combined batch-selector and frontier worker (SHA-256 `23bdac1d085944eb9bc061d4b2428310bb76079f779c40d1a0cb6310afe83ce2`) reproduced all 66 routes or guard stops and the digests of all 60 completed outputs from the timing worker.

```sh
cd docs/benchmarks/cut-rank-tree/wide-public
python3 frontier_trials.py /tmp/wide-before/worker /tmp/wide-after/worker /tmp/frontier.csv --regression --repeats 5
```
