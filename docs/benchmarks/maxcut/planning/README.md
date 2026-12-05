# Choosing which bits to condition on

December 5, 2026. A single 47-wire neighborhood prevented the [previous solver](../products/README.md) from computing the complete expected cut and eight derivatives for a 128-wire, four-layer MaxCut QAOA circuit (seed 1209). The new planner completes that calculation within the same storage and work limits. It also recovers a second graph held out of tuning. The change applies to the opt-in [parity network](../../../../crates/quantsim_core/src/core/parity_network.rs) for weighted phases and X mixers. The automatic dispatcher is unchanged.

## What made the term difficult

The circuit contains cycles. Eliminating a binary variable connects its neighbors and produces a table with one entry per joint assignment of those neighbors. Choosing a bit to fix from its initial degree can miss a bit shared by several large tables later in the elimination. In a disposable diagnostic build we costed candidate orders with relaxed bounds, without evaluating them. The smallest storage found with zero, one and two explicitly fixed bits was respectively 3,072,162, 1,772,970 and 1,253,986 complex entries per arena, each over the 1,048,576 limit. These [search results](costs.csv) are heuristic. The diagnostic allowed degrees up to 27 and disabled early stopping after eight trials, so its priorities can differ from the production search.

The [planner](../../../../crates/quantsim_core/src/core/parity_network/order.rs) now retains up to eight low-cost orders from the initial search that exceed the storage allowance by at most a factor of four. When the ordinary two-bit search finds no order within the storage allowance, it replays each retained order. It scores a bit by the size of its own output plus half the size of every earlier output containing it. Fixing that bit removes its own step and halves those earlier tables. Replay updates the graph before choosing the second bit. The compiler recalculates the actual storage and work. Summing all four assignments gives the full result, including derivatives. The existing global complement symmetry can fix a third bit with a factor of two.

For the failed term (original index 119), the accepted plan uses 681,994 entries per arena, 20.81 MiB for both together, and 11,688,108 bucket input visits per traversal across all assignments. The limits remain 32 MiB for the two numerical arenas and 16,777,216 visits. Peak process memory also includes the graph, plans and runtime. The search is incomplete. In particular, a candidate passing the storage check can still fail the work check.

## Cost of planning and evaluation

The scheduler packs each score and deterministic tie rank into one integer. It updates scores for neighbors of the eliminated bit and for vertices that can see both endpoints of a new edge. Adjacency sets use the smallest of four word counts that fits the graph. When compiling a schedule, each table goes directly to the first step consuming it, in creation order. A separate [instrumented run](profile.csv) timed candidate search and the remaining work in the scheduling loop. At 4,096 wires and four layers, search fell from 30.70 to 10.75 ms and the remainder from 10.33 to 3.69 ms. At 128 wires the corresponding changes were 280.00 to 118.79 ms and 36.65 to 15.64 ms. These timings exclude neighborhood extraction and initial leaf construction.

Apple M1 Max, local 0.4.5 development build, one native worker. Entries below are medians from three fresh processes per build, each evaluating two angle vectors. Compilation covers all distinct plans. Next is the second objective and gradient with the plans reused. Wall includes serializing the graph, process startup, extraction, compilation, both evaluations and reading the outputs. RSS is peak resident memory of the worker. A dash means the previous build declined the graph. [Paired trials](trials.csv) and [recovered graphs](recovered.csv).

| Wires | Layers | Seed | Compile ms before / after | Next ms before / after | Wall ms before / after | RSS MiB before / after |
|---:|---:|---:|---:|---:|---:|---:|
| 128 | 4 | 311 | 321.660 / 128.948 | 377.346 / 378.325 | 1098.808 / 901.603 | 45.234 / 45.469 |
| 128 | 4 | 809 | 256.007 / 102.926 | 393.376 / 393.800 | 1055.654 / 906.367 | 45.500 / 45.578 |
| 128 | 4 | 1209 | — / 225.392 | — / 660.219 | — / 1561.172 | — / 46.312 |
| 128 | 4 | 1259 | — / 121.770 | — / 271.784 | — / 680.086 | — / 41.578 |
| 4096 | 2 | 311 | 0.232 / 0.167 | 0.041 / 0.041 | 7.482 / 7.419 | 3.141 / 3.203 |
| 4096 | 3 | 311 | 1.201 / 0.634 | 0.530 / 0.529 | 13.525 / 13.039 | 3.859 / 3.953 |
| 4096 | 4 | 311 | 43.243 / 15.484 | 15.029 / 15.005 | 106.217 / 77.179 | 12.234 / 12.219 |

## Transfer and correctness

The [admission survey](admission.csv) checks 11 cubic graphs at 128 wires and four layers, including three fresh seeds (1223, 1237, 1259). Complete graphs increase from 9 to 11. All 2,047 previously admitted classes retain their assignment count, maximum scope and arena size. Both newly admitted classes also pass numerical checks. The graph set is small and comes from one generator.

The five paired timing cases have identical binary64 digests before and after for every local cut, derivative and total at each binding. A separate pass reverses the bindings to obtain local outputs at both. For the five four-layer graphs with numerical results we compare against PyTorch tensor contractions with autograd, including every original neighborhood of the two recovered graphs. Maximum absolute discrepancies are 7.89e-15 locally, 1.19e-11 for the total cut and 3.05e-11 for a total derivative. The reference uses the same definition of a neighborhood. Shallow controls compare to the previous build. Survey-only graphs have no numerical claim. All 473 core tests with all features and 15 documentation tests passed. The six parity integration tests also passed in WebAssembly under Node, including the recovered term. Clippy reports 18 existing warnings outside the parity solver.

At 4,096 wires and five layers, 6,144 edge terms reduce to 411 classes. The new planner recovers six classes representing seven edges. Three terms still fail, with 112, 97 and 117 local wires. The complete objective and gradient remain unavailable at this depth. The next experiment is to distinguish storage from work limits on those three terms. All results concern local observables. Computing a full state, sampling bitstrings and solving the optimization problem are separate tasks.

## Replay

From the parent benchmark directory build the worker with `python workspace_sweep.py build /tmp/after`. In a disposable copy, apply [baseline.patch](baseline.patch) at the repository root and build the previous worker into /tmp/before. Run the following from the candidate benchmark directory with the cached Rust dependencies and Python with NumPy.

```sh
export MAXCUT_ORDER=bfs RAYON_NUM_THREADS=1
python planning_sweep.py admission /tmp/before/worker /tmp/after/worker
python workspace_sweep.py products /tmp/before/worker /tmp/after/worker
python planning_sweep.py recovered /tmp/after/worker
python check_wasm.py
```

To regenerate a recovered reference with PyTorch, run `python torch_reference.py 128 4 SEED BINDING` with seed 1209 or 1259 and binding 0 or 1 under the same environment. The diagnostic cost and profile files come from separate instrumented builds. The replay commands above measure uninstrumented workers.
