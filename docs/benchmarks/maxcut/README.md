# Wide MaxCut with shared local circuits

December 5, 2026. The requested outputs are the expected number of cut edges and its gradient with respect to every layer angle of QAOA at one binding. The full state at 4,096 wires would contain 2^4096 complex entries. Local observables permit a much smaller computation. This experiment uses the public Quantsim reverse plan in a standalone driver. It leaves the production dispatcher unchanged. It does not produce a cut assignment, optimize angles, sample the register or establish an advantage over specialist QAOA solvers.

## Extracting and sharing neighborhoods

Each layer applies exp(−iγC) followed by exp(−iβΣX), starting from uniform positive amplitudes. C sums (1−ZZ)/2 over graph edges. Working backwards from a measured edge, mixers outside its current support cancel. Cost gates commute with each other, so all cost gates disjoint from the current support can cancel before extending that support. Each layer adds at most one hop. The product input lets us drop the remaining outside wires. This argument applies to every angle, so the derivatives can use the same neighborhoods.

Number wires in discovery order and record every required edge and mixer at each layer. Identical lists produce identical edge functions because the inputs, weights and layer parameters agree. Multiply each local result and gradient by its occurrence count. Keys use full equality and may miss other graph isomorphisms. For a second optimization, place the branches of the discovery forest contiguously in depth-first order, with the measured endpoints adjacent. This changes routing, retaining every edge including cycle closures. The Rust driver realizes ZZ phases up to a global phase using CX and basis changes, routes with SWAPs, and sums the independent Ry derivatives with the chain rule. No truncation cap is requested.

## Measurements

Apple M1 Max, local 0.4.5 development tree, one native worker. Median of three runs. Wall time includes neighborhood extraction, deduplication when enabled, serialization, launching a fresh native worker, compiling the local plans, evaluating and aggregating. Graph generation and independent checks are excluded. Peak RSS is for the native worker only. The Python planner and reference have separate allocations. The two wire orders were measured in separate sweeps. [Discovery order](bfs.csv) and [branch order](dfs.csv) include individual trials, cut values, gradients and error checks.

| Graph | Wires | Layers | Edges | Distinct circuits | Largest wires per circuit | Discovery order ms | Branch order ms | Branch worker MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle | 4,096 | 4 | 4,096 | 1 | 10 | 59.60 | 61.27 | 3.22 |
| Cubic, without sharing | 128 | 2 | 192 | 22, evaluated 192 times | 14 | 5,299.82 | 371.52 | 5.58 |
| Cubic, shared | 128 | 2 | 192 | 22 | 14 | 340.28 | 65.38 | 5.31 |
| Cubic, shared | 4,096 | 1 | 6,144 | 2 | 6 | 24.18 | 21.71 | 2.36 |
| Cubic, shared | 4,096 | 2 | 6,144 | 16 | 14 | 333.64 | 94.46 | 5.05 |

The cubic graph is a cycle plus a seeded random perfect matching, rejecting overlaps with the cycle. It is one graph per width with seed 311. The 4,096-wire depth-two cut expectation is 3,338.463, at fixed angles. Planning took 51.21 ms and native execution 38.07 ms in branch order. At 128 wires, sharing and wire ordering help independently. On the cycle, planning already dominates and branch ordering has little effect. Different widths can have different numbers of distinct local neighborhoods.

Checks use independent NumPy state vectors with direct cost phases, X rotations and forward tangent vectors. At 10 wires we checked the complete graph at every tested depth, including three layers for the cubic graph. The largest absolute difference across the cut and each derivative was 6.09e-14 across both orders. At larger widths we checked every distinct local circuit with dense tangents, worst absolute difference below 8.66e-15 per local output. This verifies local execution independently, with neighborhood extraction common to both wide calculations. The unshared control checks every repeated result against the shared representative at 128 wires. The 14-wire limit keeps dense verification small.

## Next boundary

At three layers the 4,096-wire cubic graph has 83 different keys and a maximum neighborhood width of 30. We stopped after planning. Among 6,144 rooted neighborhoods, 5,897 are trees and 247 have exactly one independent cycle. A branch contraction that retains the boundary wire history could address the trees. Conditioning on one cycle variable could cover the rest. The 128-wire control is harder in this respect, with 68 trees, 77 single cycles, 43 neighborhoods with two independent cycles and four with three. Count cycles as edges minus vertices plus one in the connected earliest cost layer. Test across seeds and irregular graphs before considering any automatic routing.

## Replay

Use Python 3.10+ with NumPy and the repository's cached Rust dependencies. From this directory run `python sweep.py` for branch order or `MAXCUT_ORDER=bfs python sweep.py` for discovery order. The driver builds a release worker in a temporary folder. Each CSV row marked width-limit represents a planning result only.

[Depth-three results with a bounded contraction and shared neighborhoods](network.md)

[Memory profile and current repeated evaluations](workspace/README.md)

[Small products in the contraction and its derivative](products/README.md)

[Planning cost, recovered graphs and the five-layer boundary](planning/README.md)

[Five-layer objective, gradients and remaining refusals](five/README.md)

[Independent evaluations with a shared buffer allowance](batch/README.md)

[Reusing value storage for derivatives](storage/README.md)

[Combining a contraction with a single-input sum](fusion/README.md)

The [work allowance experiment](allowance/README.md) recovers the complete 4,096-wire five-layer objectives for seeds 809 and 1259 using the same numerical storage limits and additional sequential assignments.

The [batch scheduling study](packing/README.md) compares worker overlap, runtime and peak RSS when lanes share a fixed numerical arena with different buffer sizes.
