# Does weighted decision-diagram sharing improve graph-phase cuts?

## Sharing identical subtree calculations · December 4, 2026

Wide graph-phase contraction already splits the free wires into modules. The public solver now gives each signed leaf phase an ID from 0 to 7. For each internal join or union, it sorts the two child IDs and looks up the operation and the sorted pair. The first occurrence evaluates the two exact parity sums. Subsequent occurrences reuse their ID. Both operations are commutative, so equal keys have identical integer coefficients by induction. Distinct small residual modules receive separate IDs. This canonicalizes the arithmetic expression for a requested amplitude. The table lives for one query, with at most one entry per internal tree node.

The selector estimates reuse once per circuit prefix. A leaf whose stored phase is fixed can take either of two signs in any requested output. For the same operation, two equal phases modulo four therefore yield at most three unordered signed combinations, and two different phases yield at most four. Counting leaf pairs beyond these bounds gives a guaranteed number of duplicate calculations across *every* address. The measured policy uses sharing when this count reaches the greater of 8 and the tree's node count divided by 16, rounded down. A long asymmetric tree with few paired leaves keeps direct arithmetic.

| Fixture | Wires | Queries | Direct / value dictionary / shared subtree ms | Peak RSS MiB in the same order |
|---|---:|---:|---|---|
| Star, shuffled wires | 2,048 | 6 | 6.949 / 6.720 / 1.997 | 5.92 / 5.05 / 5.06 |
| Hierarchy, shuffled wires | 1,024 | 6 | 19.039 / 19.295 / 17.565 | 49.45 / 49.40 / 49.39 |
| Hierarchy, logical wires | 256 | 96 | 12.011 / 13.098 / 6.587 | 5.72 / 5.89 / 5.91 |
| Star with all eight local phases available | 256 | 96 | 15.908 / 17.702 / 11.998 | 3.17 / 3.25 / 3.23 |
| Joined four-vertex path with leaves | 160 | 6 | 0.652 / 0.741 / 0.496 | 3.05 / 3.11 / 3.06 |
| Asymmetric tree, 47 active wires | 160 | 96 | 3.855 / 3.683 / 3.669 | 2.75 / 2.84 / 2.78 |
| Five free wires, 251 pinned | 256 | 6 | 0.134 / 0.134 / 0.135 | 2.78 / 2.84 / 2.81 |

Medians cover six fresh single-worker processes per method on Apple M1 Max. Method order rotates and reverses across trials. The timer covers selecting and contracting the public amplitude batch after loading the gates. RSS covers loading through output. The exact-value dictionary uses the same eligibility test as structural sharing. It computes a full integer result before probing a hash set. Hash collisions require equality of both four-integer coefficients. All 482 returned complex amplitudes across 22 fixtures were byte-identical in the three builds. Fixture reference probes use independent exact sums, including true zeros and a nonzero result that rounds to zero. Additional random addresses in extended batches are compared byte-for-byte with direct evaluation. [All 396 process measurements](subtree-trials.csv) · [Fixtures, checks and timing](subtree_trials.py) · [Value dictionary](../cut-rank-palette/tree_values.rs) · [Public solver](../../../crates/quantsim_core/src/core/compact/cut_tree.rs)

The direct control was the local small-residual build immediately before adding shared subtree arithmetic. The replay below uses the same public evaluator with its direct function selected unconditionally. Building requires macOS, the Rust dependencies and Python's standard library.

```sh
python3 docs/benchmarks/cut-rank-dd/build_subtree_workers.py /tmp/subtree-workers
python3 docs/benchmarks/cut-rank-dd/subtree_trials.py /tmp/subtree-workers/direct /tmp/subtree-workers/values /tmp/subtree-workers/shared /tmp/subtree-trials.csv --trials 6
```

## Canonical residual phase functions · December 3, 2026

**Research note, 2026-12-03.** For the graph-phase amplitude experiment, each parity key already represents one distinct normalized future phase function when all remaining path bits are free. Weighted canonicalization helped on partially measured circuits, where substituting fixed output bits before building the parity table was cheaper. All three implementations here are Python experiments with exact integer arithmetic. [Graph-phase fixtures and reference](../cut-rank/README.md) · [Decision-diagram background](https://doi.org/10.1007/978-3-031-15699-1_1)

### Why the result depends on the final H gates

Fix an elimination order and a cut. After discarding the accumulated scalar phase, the residual function for the future assignment `z` and pending CZ parity `p` is

`F_p(z) = F_0(z) · (−1)^(p·z)`.

The graph phase `F_0` has unit magnitude everywhere. If two residuals are proportional, evaluating at the all-zero suffix forces their proportionality factor to be one. Evaluating at a single wire where their parities differ gives opposite signs. Each parity is therefore a separate class at that cut. The row space of the crossing binary adjacency matrix gives the number of such parities. This statement concerns pointwise functions on the uncontracted variables, before summing them. [Quadratic sum-of-powers method](https://arxiv.org/abs/2605.29944)

When a remaining wire has no final H, its path bit is fixed by the requested output. A parity difference on that wire contributes only a scalar sign. Weighted normalization can then merge residual functions. Substituting the bit directly into the quadratic phase moves its incident CZ edges into linear signs and a global phase. Distinct parity on any remaining free wire still gives distinguishable functions.

### Fixed-order measurements

128 wires, seed 42, four requested addresses. The two halves of the rank-four bipartite graph have 2,182 CZ edges between them. Each time includes constructing the representation from the same generated graph and answering the four queries. The middle columns compare the retained nonterminal nodes of a compiled parity graph, a normalized and reduced weighted diagram, and a parity graph built after fixed-bit substitution. A compiled graph retains all levels for reuse. The production candidate's streaming table has a different memory lifetime. [All trials](trials.csv)

| Circuit | Order | Final H count | Peak classes, parity / weighted / substituted | Stored nodes, parity / weighted / substituted | Total ms, parity / weighted / substituted |
|---|---|---:|---:|---:|---:|
| Rank-four CZ graph | Wire | 128 | 16 / 16 / 16 | 1,953 / 1,879 / 1,953 | 18.10 / 18.92 / 21.10 |
| Same CZ graph | Interleaved | 128 | 256 / 256 / 256 | 28,237 / 28,237 / 28,237 | 278.65 / 314.36 / 303.83 |
| Same CZ graph | Wire | 64 | 16 / 1 / 1 | 1,953 / 122 / 64 | 15.60 / 3.76 / 1.18 |
| Disjoint pairs | Interleaved | 128 | 2 / 2 / 2 | 192 / 182 / 192 | 1.80 / 1.85 / 1.84 |
| H followed by H, all wires | Wire | 128 | 1 / 1 / 1 | 128 / 0 / 128 | 1.11 / 0.18 / 1.16 |

Weighted diagram construction took 3.81 ms on the fully mixed rank-four case in wire order. The corresponding parity graph took 2.62 ms. On the partially mixed case those times were 3.00 and 2.46 ms. Substitution and construction together took 0.64 ms. Skipping a variable with two identical outgoing edges can remove its stored test even when the number of distinct residual classes at that cut stays the same. Queries over skipped variables receive their exact Fourier factors of two or zero. The flat control exercises that distinction on every variable.

The sweep comprises matching, rank-four and random CZ graphs at 8, 22, 64 and 128 wires, two seeds, and two wire orders. Six additional controls fix half the outputs on bipartite graphs or remove all phase gates. Sixteen of 54 cases exceeded the experimental preflight cap of ten bits of cut rank. On all 32 admitted original full-H fixtures, every cut had the same number of residual classes with and without weighted normalization (verified by peak and total class counts). At 8 wires the checks enumerate every permitted address and every compatible path on the original graph. At larger widths they compare four requested exact four-integer numerators against the independently implemented forward parity transfer. Across admitted cases this covers 3,440 address/fixture pairs. These are amplitude checks.

Each cell is the median of three fresh constructions and query batches in one Python process. The measurements omit circuit parsing, graph generation and the common cut-rank preflight. The controls use one shared fixed suffix pattern per batch, so projection is charged once. Timing order is fixed and these results do not establish native timing crossovers. The evidence supports fixed-bit substitution for this graph-phase family. A separate diagram would need a different source of repeated subfunctions to justify its construction cost.

### Replay

```sh
python3 docs/benchmarks/cut-rank-dd/compare.py /tmp/cut-rank-dd.csv
```
