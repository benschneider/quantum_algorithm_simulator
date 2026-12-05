# Recovering complete five-layer MaxCut objectives under bounded storage

2026-12-05 · The [previous solver](../fusion/README.md) declined two local terms of graph seed 809 and six of seed 1259. Those terms prevented complete results for both 4,096-wire graphs. The [support profile](../../pauli-response/support/README.md) showed that sparse tables based on Pauli commutation still exceed the limits. This experiment returns to the parity network and explicitly trades more sequential work for bounded storage.

## A caller-controlled work allowance

The [Rust API](../../../../crates/quantsim_core/src/core/parity_network.rs) adds ParityPlan::with_work_limit. For example, passing 1 << 25 allows 33,554,432 bucket input visits per traversal for one observable. A visit reads one input factor for one joint assignment in a bucket. Evaluation with gradients traverses the buckets forward and backward. The allowance covers all explicit assignments together within each traversal. It excludes planning, leaf preparation and gradient accumulation at the leaves. It estimates work. Actual runtime varies. The default constructor retains its 2^24 limit. Circuit dispatch and the Pauli solver are unchanged.

The planner first searches under the smaller of the default and requested allowances. If the caller allows more work and the first search fails, it keeps up to eight promising unsliced orders from a wider search using integer costs. It progressively conditions up to eight binary variables, testing greedy orders and replays at each count. Complement symmetry, when present, fixes one additional bit with a factor of two. The actual table mappings must satisfy the original 20-bit joint scope and 2^20 forward entries before fusion. The numerical workspace for one plan remains bounded by 32 MiB including its adjoint region. The batch arena has a separate shared bound. RSS also includes the graph, plan metadata, runtime and other scratch.

Conditioning partitions the exact sum over histories. Each assignment reuses the same buffers and updates the parity of its affected leaf factors. Summing all values and derivatives gives the original contraction up to floating-point rounding. The change extends the search and reuses the existing evaluator. No term is dropped. The per-plan visit count uses checked arithmetic and the cap is checked before fusion, so reported counts can be lower than the allowance required for admission. Search is heuristic and returns the first accepted order. An increased allowance can change the plan for a formerly rejected term.

| Per-term visits allowed | Seed 809 recovered | Seed 1259 recovered |
|---:|---:|---:|
| 2^24 (default) | 0/2 | 0/6 |
| 2^25 | 2/2 | 2/6 |
| 2^26 | 2/2 | 4/6 |
| 2^27 | 2/2 | 4/6 |
| 2^28 | 2/2 | 6/6 |

At the first tested powers of two that recover each complete graph, the eight terms use 8–64 assignments and 23.09–144.00 million visits per traversal after fusion. Their largest numerical arena is 15.72 MiB. See the [per-term sweep](admission.csv). Every previously admitted term retained its assignment count, visits, scope and arena bytes at all five allowances. The new method does exceed the previous work budget. It is an opt-in way to finish a calculation when memory is the limiting resource.

## Complete calculations

Each graph is a cycle plus a random perfect matching with 6,144 edges. Five QAOA layers use ten shared angles. The objective sums the expected cut contribution of every edge. A local circuit is extracted for each edge, with equivalent circuits evaluated together after checking a wire permutation. See the [original workload](../five/README.md). These are expectations and analytic derivatives for two bindings. No full state, shot sampling or search for an optimal cut is involved.

The reference uses a different tensor factorization, scheduling and PyTorch autograd. Independent Python extraction checks permutations of all phases and mixers and the readout. Exact relabeled circuits are matched by SHA-256 of their certificates across graphs. The [saved seed 311 values](../five/reference-0.csv) and [second binding](../five/reference-1.csv) cover the shared circuits. The [new reference](reference.csv) adds 480 distinct circuits at both bindings. All ten derivatives are checked for each local term. The independent total uses accurate summation of multiplicity-weighted reference values. The native driver returns the individual terms for the first binding and totals for both. A separate reversed run checks the other binding's local terms.

One local macOS arm64 machine, Rust 1.99.1, 0.4.5 development checkout based on d845f84. Three fresh processes per configuration, plus the reversed check. Median of the three forward-order trials. Planning includes compiling the distinct plans and excludes graph extraction. Reuse covers the full cut and all ten derivatives at the second binding. Wall includes graph serialization, launching the worker, extraction, planning, evaluation at both bindings and reading results. Graph generation, certification and independent references are outside the timed region. RSS covers the native worker. Seed 311 is the control at the larger allowance. Seed 809 uses 2^25 and seed 1259 uses 2^28.

| Seed | Workers | Arena cap MiB | Plan ms | Reuse ms | Wall ms | Peak RSS MiB |
|---:|---:|---:|---:|---:|---:|---:|
| 311 | 1 | 32 | 1943.7 | 1355.3 | 4851.3 | 87.1 |
| 311 | 8 | 32 | 292.5 | 480.1 | 1451.5 | 104.9 |
| 311 | 8 | 128 | 293.9 | 188.4 | 891.6 | 200.9 |
| 809 | 1 | 32 | 2507.6 | 1527.1 | 5770.6 | 91.3 |
| 809 | 8 | 32 | 344.4 | 553.1 | 1661.3 | 108.4 |
| 809 | 8 | 128 | 375.0 | 211.6 | 1017.4 | 204.2 |
| 1259 | 1 | 32 | 3102.0 | 2232.2 | 7783.2 | 89.3 |
| 1259 | 8 | 32 | 602.2 | 1023.7 | 2878.0 | 106.4 |
| 1259 | 8 | 128 | 511.6 | 309.3 | 1349.1 | 202.4 |

| Seed | Classes | Cut at binding 0 | Cut at binding 1 | Max local value error | Max local gradient error | Max total value error | Max total gradient error |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 311 | 411 | 3218.045689926 | 3389.713414203 | 4.44e-16 | 2.54e-14 | 4.55e-12 | 5.46e-11 |
| 809 | 432 | 3218.323319105 | 3389.983757876 | 9.99e-16 | 1.33e-14 | 5e-12 | 5.28e-11 |
| 1259 | 414 | 3218.516799063 | 3390.179719077 | 1.55e-15 | 2.24e-14 | 5.46e-12 | 5.55e-11 |

All [36 processes](trials.csv) passed the reference checks. At each binding the complete local and aggregate output digest is identical across worker and memory settings, including the saved digest for seed 311. The two hardest terms have many more visits than a typical plan, although their buffers are comparatively small. With eight workers, seed 1259 needs 1.024 s per new binding at 32 MiB and 309 ms at 128 MiB. The current scheduler groups jobs into bands by the number of equal-size buffers that can run together. A useful next test is to measure how much time lanes spend idle between these bands and whether differently sized buffers can share the same arena more effectively. This could improve throughput without increasing the storage cap or changing the order of arithmetic within a term.

The Rust checks cover a recovered 102-wire cyclic term, an odd terminal phase that removes the complement shortcut, tight work limits, invalid inputs and refusal of oversized leaves. All 486 core tests with all features, 17 documentation tests and 12 parity integration checks under WebAssembly passed. Clippy reported 20 warnings in other modules. The complete graph trials ran natively. These measurements use three graph seeds at one width and depth. The work allowance for each difficult graph was chosen from the admission sweep. The results establish coverage for these graphs. Search and evaluation costs can grow on other graphs.

## Replay

From the parent directory, with NumPy and cached Rust dependencies, run the following. Generating reference data also requires PyTorch. It launches four reference processes, each using one Torch worker. Use a disposable checkout when applying the [reverse patch](baseline.patch) to replay earlier worker builds. It restores the previous library and worker sources.

```sh
python batch_sweep.py build /tmp/work
python allowance_sweep.py admission /tmp/work/worker
python allowance_sweep.py reference /tmp/work/worker > /tmp/reference.csv
python allowance_sweep.py trials /tmp/work/worker
python check_wasm.py
```

The trials command reads the saved reference file. The reference command generates the supplemental values, with seed 311 checked against the pinned representative list. The worker's PARITY_VISITS setting is optional. Leaving it unset selects the existing default API.

The [scheduler follow-up](../packing/README.md) profiles idle time and tests running jobs with differently sized buffers together. Its reverse patch restores the batch scheduler used in this study.
