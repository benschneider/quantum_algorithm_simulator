# Public amplitude lookup on wide graph phases

The [narrow-separator follow-up](frontier.md) extends this readout to larger unresolved regions, including shuffled 2,048-wire cycles and dense complements of narrow grids. The [rectangular grid sweep](grid-widths.md) measures the precision and boundary-width crossovers. The [four-way comparison](frontier-allowance.md) measures the effect of trying alternative starting wires and allowing 8 MiB of scratch. The [narrow-frontier comparison](frontier-near-tie.md) measures the memory cost of close traversal choices. The [reference audit](frontier-accuracy.md) checks numerical accuracy against exact path sums. The [wider seeded measurements](wider-grid-marginals.md) check complete shots through indexed amplitudes.


December 4, 2026. These circuits start with one H on every wire, apply CZ couplings and eighth-root phase gates, and finish with H on the measured subset. Six requested amplitudes include the zero address, a single flipped bit, all ones, a seeded random address, a high single bit and a duplicate. Each gate is a separate authored column. The wire permutation moves the whole circuit and every queried address together. The logical state and outputs therefore stay the same across layouts.

The hierarchy alternates complete joins and disjoint unions of two equally sized modules. The circuit records only its individual gates. Quantsim must recover useful groups from the couplings. Each independent reference retains the exact four integer coefficients of the numerator through its entire contraction. One reference uses the known logical hierarchy, grouping paths by parity on each side of a join. A second sweeps physical interactions in logical wire order and groups paths by their pending CZ signs. It only adds or rotates coefficients. Both must return identical integers for every requested address before conversion to complex binary64 at high decimal precision. Star references additionally sum over the two possible hub bits. The induced-path control directly enumerates the four core bits.

## Rank-one tree measurements

Each process receives a 256 MiB live-heap and prospective resident-memory guard, one native worker and a five-second deadline. Peak RSS covers gate-list input, circuit construction and readout. The public time starts after the circuit and the wide addresses have been read and ends when `Circuit::amplitudes_prefix` returns. A guard stop prevents the prospective allocation. Its observed RSS can consequently fall below the cap. Medians are from three fresh processes per build and fixture, alternating the two builds in each round. [Process measurements](trials.csv) · [Fixture and two independent evaluators](bench.py) · [Public worker](lookup.rs)

The previous worker completed four of 19 fixtures. The new worker completed 18. All 14 newly completed fixtures selected the tree route, and the six requested values agreed with the independent references to a maximum relative complex error of 2.94 × 10⁻¹⁶ on nonzero binary64 reference outputs. The logical and shuffled hierarchy lookups returned identical amplitude bytes. Sampled timings are local observations on Apple M1 Max.

| Circuit | Qubits | Gates | Previous result | New public ms | New peak MiB |
|---|---:|---:|---|---:|---:|
| Hierarchy, logical | 256 | 23,240 | heap guard | 1.987 | 5.95 |
| Hierarchy, shuffled | 256 | 23,240 | heap guard | 2.284 | 5.97 |
| Hierarchy, logical | 512 | 90,342 | RSS guard | 6.468 | 15.89 |
| Hierarchy, shuffled | 512 | 90,342 | RSS guard | 7.598 | 15.97 |
| Hierarchy, logical | 1,024 | 355,378 | heap guard | 21.014 | 49.91 |
| Hierarchy, shuffled | 1,024 | 355,378 | heap guard | 19.027 | 49.86 |
| Hierarchy, 384 final H | 512 | 90,214 | RSS guard | 5.511 | 16.08 |
| Connected graph with one P₄ wire pinned | 160 | 1,528 | RSS guard | 0.655 | 3.06 |
| Star, all final H | 2,048 | 8,191 | RSS guard | 6.432 | 5.98 |

The 160-wire connected graph contains a four-vertex induced path (P₄). With all final H gates both workers reach the RSS guard. Removing one final H pins an internal vertex of the path, exposing a decomposable remaining graph. On 256-wire stars the one-H control kept its existing compact route whether the H acted on the hub or a leaf. With two or five H gates the new tree route completed in 0.134–0.144 ms, including both hub-and-leaf and leaves-only cases; the previous worker stopped before producing a result. Disjoint pairs and a four-wire path with spectators also stayed on the compact route. Those two controls paid 32–35 µs more in this run. All four previously completed outputs were byte-identical across revisions. This experiment measures indexed amplitudes; sampling, state export and energy optimization are separate operations.

The 2,048-wire star tests a numerical boundary. Its largest reference coefficient has 1,814 bits. For address zero the physical amplitude is about (1.9019471742625676 − 0.7878123144967399 i) × 10⁻⁷¹. One different requested amplitude has a nonzero exact numerator and rounds to zero in the public complex-f64 format. In contrast, the twin-wire control has an exact symmetry zero. Its indistinguishable, nonadjacent twins have identical neighborhoods and zero local phase. Flipping both leaves every phase unchanged and cancels outputs whose two signs disagree. The two occurrences of that address return exactly zero.

## Replay

Use macOS, Rust 1.99.1 and Python. Build the same worker against the core sources immediately before and after adding the wide graph route. The pre-change baseline was a local worktree based on `18104c6`, with the earlier 128-wire cut-rank, Boolean-path and Fourier-window routes already present. On a checkout containing the new route, skipping the `cut_tree::try_batch` attempt for wide wires in `compact/amplitude.rs` provides a behavioral comparison with the old fallback. [Builder, fixtures and checks](bench.py)

```sh
cd docs/benchmarks/cut-rank-tree/wide-public
python3 bench.py --build /tmp/wide-before --core /path/to/before/crates/quantsim_core
python3 bench.py --build /tmp/wide-after --core /path/to/after/crates/quantsim_core
python3 bench.py --before /tmp/wide-before/worker --after /tmp/wide-after/worker --output /tmp/wide-trials.csv
```

The archived before and after worker SHA-256 digests are `9c9f0635309fd4020d993b0dfbbff8e5bf22efcb68fe784145c91faa5874a041` and `db4be61b05488e7ffcb5ab98ac7f4295ca36fda1f3674c16a0f0a72ee5613b36`. The archived CSV records a result digest for every completed call.

## Small residuals inside a larger tree

December 4, 2026. The rank-one tree stopped when a free region and its graph complement were both connected. The new worker evaluates up to ten bits in such a region and groups its exact sums by even or odd parity. Recursive complete joins and disjoint unions provide this two-value interface to the rest of the circuit. The same build reuses identical subtree contractions when the planner detects repeated leaf pairs. The worker receives individual gates in physical wire order.

All 19 fixtures above were rerun against the original rank-one tree, along with seven additional cases. The original tree completed 18 of these 26 cases, and the new worker completed 25. The following 160-qubit circuits share a large independent set joined to each wire of the indicated core. Timings include planning and six amplitude queries on one worker. Each value is the median of three fresh processes on Apple M1 Max with the same 256 MiB guard. [156 process records](residuals.csv)

| Core inside the circuit | Order | Gates | Prior lookup | New lookup ms | New peak MiB |
|---|---|---:|---|---:|---:|
| Four-wire path | Shuffled | 1,529 | RSS guard | 0.520 | 3.14 |
| Five-wire path | Shuffled | 1,681 | RSS guard | 0.540 | 3.17 |
| Five-cycle and six-wire path | Shuffled | 2,551 | RSS guard | 0.548 | 3.25 |
| Seeded eight-wire graph | Shuffled | 2,130 | RSS guard | 0.551 | 3.22 |
| Ten-cycle | Logical | 2,412 | RSS guard | 0.551 | 3.27 |
| Ten-cycle | Shuffled | 2,412 | RSS guard | 0.569 | 3.27 |
| Eleven-cycle | Shuffled | 2,552 | RSS guard | RSS guard | 131.53 at stop |
| Same eleven-cycle, one output pinned | Shuffled | 2,551 | RSS guard | 0.554 | 3.27 |

Two independent integer evaluations agreed on the requested numerators. Across the tree outputs the largest relative error against representable nonzero reference values was 2.94 × 10⁻¹⁶. Every previously completed control returned byte-identical amplitudes across builds. The mixed-circuit handoff additionally returned all 2,580 complex amplitudes byte for byte across four seeds, including continuous rotations. The largest absolute difference from independent dense evolution on the 16 participating wires was 1.87 × 10⁻⁹. [Mixed-gate trials](residuals-mixed.csv) · [Reference constructions](bench.py)

Four original controls were also repeated in 15 paired fresh processes per variant. The timing covers the public lookup with planning. [All 120 control runs](residuals-controls.csv)

| Circuit | Qubits | Prior ms | New ms | Prior / new peak MiB |
|---|---:|---:|---:|---:|
| Hierarchy, logical | 256 | 1.799 | 1.499 | 5.80 / 5.89 |
| Hierarchy, logical | 1,024 | 18.776 | 17.408 | 49.36 / 49.42 |
| Hierarchy, shuffled | 1,024 | 18.788 | 17.494 | 49.38 / 49.45 |
| Star, shuffled | 2,048 | 6.484 | 1.959 | 5.98 / 5.06 |

### Sweep by query count

Sixteen interacting wires are scattered over a 160-wire register. A ten-cycle is joined to six further wires, giving one ten-bit residual. The address stream is a seeded sample without replacement of the active space. Every reported result was checked against an independent full Walsh transform on all 65,536 binary inputs, using integer coefficients throughout the transform. Each sweep point ran four fresh processes per method with rotated build order. The direct control enumerates local paths separately at every address. The forced Walsh control prepares all local sums before the first query. Both forced variants bypass the batch admission price. [Complete timings and peak RSS](residuals-work.csv) · [Exact transform and replay](residual_work.py)

| Queries | Existing compact ms | Forced direct ms | Forced Walsh ms | Automatic ms | Automatic route | Peak MiB, compact / auto |
|---:|---:|---:|---:|---:|---|---:|
| 1 | 14.058 | 0.077 | 0.077 | 0.074 | CutRankTree | 5.03 / 2.62 |
| 10 | 12.930 | 0.131 | 0.113 | 0.126 | CutRankTree | 5.03 / 2.62 |
| 11 | 13.052 | 0.131 | 0.115 | 0.115 | CutRankTree | 5.03 / 2.63 |
| 56 | 12.952 | 0.384 | 0.276 | 0.276 | CutRankTree | 5.05 / 2.66 |
| 256 | 13.025 | 1.504 | 1.005 | 0.999 | CutRankTree | 5.07 / 2.71 |
| 1,024 | 13.046 | 5.710 | 3.623 | 3.634 | CutRankTree | 5.17 / 2.84 |
| 2,048 | 13.562 | 11.254 | 7.186 | 7.202 | CutRankTree | 5.31 / 3.02 |
| 2,856 | 13.883 | 15.621 | 10.063 | 10.031 | CutRankTree | 5.39 / 3.04 |
| 2,857 | 14.013 | 15.146 | 9.765 | 14.075 | Compact | 5.39 / 5.48 |
| 4,096 | 14.484 | 22.441 | 14.409 | 14.635 | Compact | 5.38 / 5.44 |
| 8,192 | 16.003 | 44.823 | 28.512 | 16.100 | Compact | 5.77 / 5.84 |

The planner charges the transformed table once and charges the remaining tree traversal by the participating wires and packed masks. The automatic transition on the ten-cycle is conservative. At 2,857 queries the automatic route took 14.08 ms, and the forced Walsh route still took 9.77 ms. At 4,096 the two were within 0.3 ms, and at 8,192 the compact route was faster. A second seed places an eight-wire random graph and nine other participating wires across 241 physical wires. Its forced Walsh / compact timings were 2,048 queries (9.86 / 30.30 ms, CutRankTree), 4,096 queries (19.65 / 31.42 ms, CutRankTree), 8,192 queries (38.82 / 34.12 ms, Compact), with the automatic route in parentheses. Both query sweeps check exact integer reference sums. The measured crossover varies with circuit shape and hardware. [Second shape and width](residuals-work-random.csv)

### Replay

The before worker SHA-256 is `db4be61b05488e7ffcb5ab98ac7f4295ca36fda1f3674c16a0f0a72ee5613b36`, the direct residual control is `ec9705e30cb1b6c30b8e4ad66604294c0f7659bdd1bc0295d02bc186ee20232e`, the forced Walsh control is `c9000fca49124c8a5b393e708d33453568e7a6c1231da4be2a48f3a8f7b510a7`, and the final worker is `ecb0f4d309982c7560cda800b2554467d90b6b74b131b5d3a270e4f3916851f9`. Build against the corresponding source snapshots as in the instructions above. In the final source, forcing the residual branch of `partition` to decline and disabling subtree sharing gives a behavioral baseline. To run the two forced controls, retain the ten-wire limit, set the batch work limit to the maximum u64 value, and force the direct or prepared residual table. From this directory run the following commands.

```sh
python3 bench.py --small-residuals --before /tmp/wide-before/worker --after /tmp/wide-after/worker --output /tmp/residuals.csv
python3 bench.py --small-residuals --only 256:hierarchy:logical --only 1024:hierarchy:logical --only 1024:hierarchy:shuffled --only 2048:star:shuffled --repeats 15 --before /tmp/wide-before/worker --after /tmp/wide-after/worker --output /tmp/residuals-controls.csv
python3 ../mixed_public.py /tmp/wide-before/worker /tmp/wide-after/worker /tmp/residuals-mixed.csv
python3 residual_work.py /tmp/wide-before/worker /tmp/wide-after/worker /tmp/residuals-work.csv --direct /tmp/wide-direct/worker --walsh /tmp/wide-walsh/worker
python3 residual_work.py /tmp/wide-before/worker /tmp/wide-after/worker /tmp/residuals-work-random.csv --direct /tmp/wide-direct/worker --walsh /tmp/wide-walsh/worker --random-core
```
