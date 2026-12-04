# Binary cut-rank contraction of graph phases

**December 4, 2026.** The public Rust solver now uses binary join/union trees on eligible graph phases through 2,048 wires. [Native before/after measurements](wide-public/README.md)

**December 3 experiment.** Relabeling the same 128-wire hierarchy changed Quantsim's public amplitude call from 1.04 ms to a prospective 256 MiB allocation stop. The graph contains a binary decomposition that survives any relabeling. A Python experiment recovers it from its adjacency matrix, builds its transitions once and returns the same four exact cyclotomic numerators. At 1,024 wires, using the whole tree also saves work relative to visiting the wires in the tree's inferred leaf order. [Public guard runs](public-controls.csv) · [All 288 Python trials](trials.csv)

## Computation

The circuit prepares a uniform superposition, applies CZ edges and integer T phases, then applies H to every wire. An amplitude at address y equals a quadratic phase sum divided by 2ⁿ. Each subtree S combines assignments x with the same external parity p = A[outside,S]x over GF(2). Its table stores their signed sum in the basis 1, ω, ω², ω³ with ω⁴ = −1 and ω = exp(iπ/4). A representative assignment is sufficient when compiling each class.

At a binary join, the cross phase between a left class p and a right assignment z is (−1)^(p·z). Replacing z by the right class's representative leaves this sign unchanged since they induce identical parity on all left wires. Restricting the XOR of the two external parities to the parent's exterior gives the parent key. Each child-pair contribution is the signed product of its two four-integer coefficients. This prices 2^(k_left+k_right) products at that join, where k is the measured binary rank of the corresponding cut. The streaming linear comparison instead performs two signed additions or phase rotations for every input class. All counters are arbitrary-precision integers. A comparison based only on maximum cut width misses this difference. [Quadratic sums-of-powers, de Colnet et al.](https://arxiv.org/abs/2605.29944) · [Implementation](bench.py)

The planner recursively splits disconnected components of the induced graph or its complement and balances multiway splits. Where both are connected it splits the remaining wires in half in physical order. The fully decomposable hierarchy alternates complete joins and disjoint unions in a balanced binary tree. This graph construction exercises complemented and ordinary components. The planner receives no construction tree or wire labels. Its measured widths belong to the returned tree or specified linear traversal. Finding an optimal rank-decomposition and expanding arbitrary Clifford+T circuits into quadratic sums remain separate problems. [Complement reducible graphs, Corneil et al.](https://doi.org/10.1016/0166-218X(81)90013-5)

## Outcomes

Each entry gives total milliseconds for graph planning, transition construction and four lookups. Graph and query generation are outside the timer. Three fresh single-process Python 3.13.2 trials per method on M1 Max rotate execution order. Both methods reuse prebuilt transitions across outputs. The peak RSS columns cover the entire process through readout. Verification runs afterwards. The planner declines cuts above rank 10 or a single join above 65,536 child pairs. Declined methods have no readout timing. [Timings, split costs, peak RSS and exact-output digests](trials.csv)

| Circuit | Wires | Order | Linear, physical ms | Linear, inferred ms | Binary ms | Cut ranks, physical / inferred / binary | RSS MiB, inferred / binary |
|---|---:|---|---:|---:|---:|---|---|
| Disjoint pairs | 64 | Interleaved | 0.59 | 0.70 | 0.93 | 1 / 1 / 1 | 22.5 / 22.5 |
| Dense rank-four bipartite | 128 | Natural | 8.35 | 8.58 | 15.08 | 4 / 4 / 4 | 22.9 / 22.7 |
| Same rank-four graph | 128 | Interleaved | 119.82 | 119.74 | 1,390.11 | 8 / 8 / 8 | 24.9 / 36.3 |
| Random CZ | 64 | Natural | Declined | Declined | Declined | 31 / 31 / 31 | 22.5 / 22.5 |
| Join/union hierarchy | 64 | Shuffled | Declined | 1.69 | 1.37 | 21 / 3 / 1 | 22.7 / 22.6 |
| Join/union hierarchy | 256 | Shuffled | Declined | 10.16 | 6.13 | 87 / 4 / 1 | 22.9 / 22.8 |
| Join/union hierarchy | 1,024 | Shuffled | Declined | 65.44 | 28.17 | 336 / 5 / 1 | 24.0 / 23.6 |

On the 1,024-wire shuffled hierarchy, binary planning took 12.25 ms and evaluation 15.92 ms. Inferred linear planning took 13.10 ms and evaluation 52.34 ms. The binary tree used 4,089 child pairs per query, compared with 21,036 linear branch visits. All 216 admitted timed trials checked all four output numerators against the original linear parity evaluator in a feasible order or against direct enumeration at eight wires. An additional exhaustive suite checked all 256 addresses across four families, two seeds and two layouts, 4,096 exact numerators in total.

The guarded native public API used the existing compact route at 16 wires in both layouts. At 64 and 128 it selected its existing cut-rank method in natural order (0.127 and 1.041 ms). Shuffling only the wire labels stopped each of six fresh runs at the prospective RSS check, before the requested allocation was made. RSS at stop was approximately 132 MiB. Exact binary numerators agree across the two layouts. Every successful public call agrees with their independently normalized complex amplitudes. This check uses an actual authored circuit and includes solver selection. The 256- and 1,024-wire entries use the research evaluator, beyond the native graph representation's current 128-wire bound. [Public API controls and build fingerprint](public-controls.csv)

**Integration decision.** Reuse the existing graph-phase parser and fixed-output substitution. When the physical linear order fails, try the inferred leaf order with the existing linear kernel first. A binary kernel would also need to price signed cyclotomic products, transition storage and query count. The interleaved dense rank-four control makes this particularly important. The new hierarchy case merits a bounded public reordered-linear trial before adding another production kernel.

## Replay

From the repository root, the experiment requires Python's standard library. The public control uses the existing macOS allocation guard and the Rust core's release build.

```sh
python3 docs/benchmarks/cut-rank-tree/bench.py --verify
python3 docs/benchmarks/cut-rank-tree/bench.py --output /tmp/cut-tree.csv
python3 docs/benchmarks/cut-rank/native_trials.py --build /tmp/tree-public
python3 docs/benchmarks/cut-rank-tree/public_check.py /tmp/tree-public/worker /tmp/tree-public.csv
```

## General-circuit handoff · December 4, 2026

One physical program can move in and out of a solver's operating range as the caller steps through it. This check uses 16 active wires scattered over a 151-wire register. Four independent seeds change their placement, phase gates, gate order and query addresses. A separate complex128 statevector evolves the authored gates in the 16 active dimensions, with the original continuous rotation parameters rounded to the Rust gate parameter precision. Each case requests 129 physical addresses, including a duplicate and an impossible spectator outcome.

| Circuit at readout | Public route | Amplitudes checked | Maximum absolute difference |
|---|---|---:|---:|
| Hierarchical graph phase with final Hadamards | CutRankTree | 516 | 1.20 × 10⁻¹⁶ |
| Same circuit followed by CX and SWAP | CutRankTree with address remapping | 516 | 6.94 × 10⁻¹⁷ |
| Same circuit followed by a continuous Ry | Compact | 516 | 1.88 × 10⁻¹¹ |
| Same circuit followed by a seeded mixed-gate suffix | Compact | 516 | 8.83 × 10⁻¹⁰ |
| Seeded mixed gates directly after preparation | Compact | 516 | 1.87 × 10⁻⁹ |

The mixed circuits combine H, T, CX, CZ, SWAP and continuous Ry/Rz. All 1,548 fallback amplitudes were byte-identical across the two builds. The CSV records median public lookup times from three fresh processes per build and fixture. The dense cross-check covers 16 interacting qubits. Wide connected hierarchies have a separate guarded benchmark. [Seed-level results](mixed-public.csv) · [Independent evolution and replay](mixed_public.py) · [Wide public benchmark](wide-public/)

Build both guarded workers as described in the wide-public benchmark and run the comparison with NumPy installed.

```sh
python3 docs/benchmarks/cut-rank-tree/mixed_public.py /tmp/wide-before/worker /tmp/wide-after/worker /tmp/mixed-public.csv
```
