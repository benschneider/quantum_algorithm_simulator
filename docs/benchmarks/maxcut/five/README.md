# A complete five-layer cut expectation and gradient

December 5, 2026. The [previous planner](../planning/README.md) declined three edge terms of the 4,096-wire cubic graph at five layers (seed 311). The new planner computes the contribution of all 6,144 edges and the derivatives with respect to all ten QAOA angles. At the first [binding](../five_sweep.py) the expected cut is 3218.045689925577. At the second it is 3389.7134142028694. The calculation uses exact contractions in binary64 arithmetic, without truncation or shot noise. It does not find an optimal bitstring or produce the full state. The benchmark uses the opt-in parity solver. Production dispatch is unchanged.

## Why three terms failed

In a diagnostic build with only the work check disabled, classes 29 and 214 had orders requiring 17,979,172 and 18,350,012 input visits respectively. Each plan summed four assignments. Class 140 still failed its storage check. A separate pilot with 768 trials per slice count found a plan for all three, showing the refusals were due to the search. The production change keeps the original search first and leaves both resource limits intact.

The [additional search](../../../../crates/quantsim_core/src/core/parity_network/order.rs) is lazy. It first replays retained orders with one or two bits selected by the size of the intermediate tables containing them. It also tries up to eight new orders for each selected set of bits, since removing a bit changes the graph. Conditioning one bit requires just two assignments. If these trials fail and every parity phase and the measured Z product have even arity, the planner tries delaying its symmetry choice. It costs up to 96 orders with no bits fixed, keeps the eight smallest within 16 times the entry allowance, and selects three bits in succession by their projected effect on storage. The factor of 16 applies to integer cost estimates only. It tries the projected order and eight new orders after fixing those bits. One bit is fixed by global complement symmetry, which doubles the answer. The other two bits are summed over all assignments. All candidate schedules face the original storage, scope and work checks. This changes the ordering of an exact sum. The choice requires no information about graph family, width, seed or parameter values.

| Class (zero based) | Local wires | Assignments | Entries per arena | Input visits per traversal |
|---:|---:|---:|---:|---:|
| 29 | 112 | 2 | 738,836 | 6,157,202 |
| 140 | 97 | 4 | 969,790 | 16,679,772 |
| 214 | 117 | 2 | 1,008,682 | 8,528,478 |
| Limit | | 4 | 1,048,576 | 16,777,216 |

The work count covers one traversal across all assignments. The derivative needs a forward and a reverse traversal. The public plan now exposes this count through `input_visits()`. The pair of numerical arenas can use up to 32 MiB. Metadata for the whole set of plans, graph extraction and the process itself contribute to peak RSS. More expensive searches may increase planning time on rejected circuits.

## Runtime and transfer

Apple M1 Max, one worker, local 0.4.5 development tree. Medians use three fresh release processes per case and two parameter settings per process. The reversed verification run is excluded. Wall covers input serialization, launch, extraction, compilation, both evaluations and reading outputs. The largest numerical workspace at depth five uses 31.82 MiB. [Five-layer trials and all ten total derivatives](trials.csv), [paired controls](controls.csv).

| Layers at 4,096 wires, seed 311 | Distinct plans | Compile ms | Reused evaluation ms | Two-binding wall ms | Peak RSS MiB |
|---:|---:|---:|---:|---:|---:|
| 4 | 54 | 15.48 | 15.27 | 78.01 | 12.31 |
| 5 | 411 | 1,927.70 | 1,415.21 | 4,944.62 | 99.36 |

Depth five has both more classes and more expensive contractions per class. Extraction takes 174 ms and the first evaluation takes 1,413 ms. At depth four the corresponding previous build took 16.04 ms to compile, 15.55 ms for a reused evaluation and 79.01 ms wall. All five paired controls retain identical binary64 digests for the local outputs and totals at both bindings. No speedup is claimed on those controls.

| Wires | Seed | Classes | Rejected edge terms before → after | Verification |
|---:|---:|---:|---:|---|
| 4,096 | 311 | 411 | 3 → 0 | Complete values and gradients |
| 4,096 | 809 | 432 | 6 → 2 | Planning only |
| 4,096 | 1259 | 414 | 13 → 6 | Planning only |
| 8,192 | 311 | 188 | 0 → 0 | Planning only |

The [survey](admission.csv) compares assignment count, scope and arena size for every previously accepted class. All are unchanged. A single rejected term prevents a complete objective. This remains a heuristic with partial transfer to other graphs. The larger graph illustrates how the number of distinct local neighborhoods can fall as width increases at fixed depth.

## Verification and replay

The [driver](../five_sweep.py) checks the native extraction against Python for all 1,938 original neighborhood keys and multiplicities. For every group it independently constructs a permutation, checks bijectivity and the measured edge, and compares all relabeled phase edges and mixer wires in every layer. This certifies sharing within each group. The saved references use independent PyTorch tensor factorization and autograd on all 411 representatives at [binding zero](reference-0.csv) and [binding one](reference-1.csv). The reference planner needed an adaptive choice of conditioned variables for two classes. Rust and Python use the same local-observable definition. There is no dense full-register reference at this width.

The largest absolute local cut and derivative differences are 4.45e-16 and 2.54e-14 across both settings. Summing the original multiplicities with Python's `math.fsum` gives maximum total differences of 4.55e-12 for cut and 5.46e-11 for a derivative. The reversed pass checks every local value and derivative at the second setting. All 475 core tests with all features and 15 documentation tests passed. All eight parity integration tests ran under Node WebAssembly, including the two new regressions for classes 29 and 140. Clippy reports 18 existing library warnings outside the parity solver.

Build the release worker from the parent directory with `python workspace_sweep.py build /tmp/after`. In a disposable copy apply [the reverse patch](baseline.patch) from the repository root and build the previous worker in /tmp/before. From the parent benchmark directory run the following with NumPy. PyTorch is needed only to regenerate reference data.

```sh
python planning_sweep.py wide /tmp/before/worker /tmp/after/worker
python five_sweep.py certify /tmp/after/worker
python five_sweep.py trials /tmp/after/worker
MAXCUT_ORDER=bfs python workspace_sweep.py products /tmp/before/worker /tmp/after/worker
python five_sweep.py reference /tmp/after/worker 0
python five_sweep.py reference /tmp/after/worker 1
python check_wasm.py
```
