# Depth four under the same contraction budget

December 5, 2026. The [depth-three experiment](../network.md) identified two different obstacles. The 4,096-wire cubic graph fit at depth four but needed expensive intermediate tables. On the 128-wire graph 91 of 192 local terms exceeded the budget. Both graphs now have completed cut expectations and all eight derivatives, checked at two angle vectors. The more cyclic 128-wire graph is still substantially more expensive. The workload is evaluation of a variational objective. It does not find an optimal cut or sample assignments.

## What changed in the core

The [opt-in parity plan](../../../../crates/quantsim_core/src/core/parity_network.rs) still sums the same complex amplitudes and their derivatives. The changes apply to weighted parity circuits with X mixers, independent of the graph generator. There is no MaxCut recognizer in the core and no change to the automatic dispatcher.

1. Start with the original minimum-degree order. When it uses fewer than 8,192 intermediate entries, keep it. Otherwise compare degree and fill heuristics. Fill counts the connections added among neighbors when a variable is eliminated. Score the candidate by the sum of the sizes of its intermediate tables. The first eight trials include different deterministic tie choices, with early exit for smaller plans. If none fit the storage bound, try perturbed priorities up to 96 trials per number of sliced bits. The final compiler also checks the work bound. The search is heuristic and can miss an admissible order.
2. When every phase and the measured Z product have even arity, complementing all bits on both branches preserves each complete term in the sum. Mixer entries depend on whether their two bits agree. Each history has a distinct partner. Fix one bit to zero and double its contribution, including the derivative. This rule is disabled for odd phases or odd measured strings. The unspecialized order stays available.
3. When a single pass fails, fix one or two additional bits and evaluate all two or four assignments sequentially. Each leaf uses the parity of its assigned bits. The assignments reuse the same arena and mappings, and all contributions are summed. No assignments are discarded. The 2²⁴ limit on bucket input visits per traversal counts the work across all assignments. We preserve the 2²⁰ complex-entry bound in each of the two arenas, totaling 32 MiB per local evaluation. Metadata, scratch space and allocator retention are outside that bound.

On seed 311, adjacent prototypes reduced the 128-wire refusals from 91 to 50 with three greedy orders, then to 16 with 19 tie variants, then to six with complement symmetry in the 19-trial search. The final search plus explicit assignments admitted all 192. Three terms needed two assignments each. The other 189 needed one. These are diagnostic variants with different search rules. The final before/after runs below are reproducible from the reverse patch.

## Runtime and memory

M1 Max, native release, one worker. Local 0.4.5 development tree. Both builds use the same neighborhood extraction and relabeling. First wall time includes file preparation from the edge list, process launch, extraction, compilation, evaluation, aggregation and receiving results. Reused time is for the second distinct binding inside the native worker, measured in a separate two-binding run. The table gives medians of three fresh processes per configuration with interleaved build order. Compilation is included in first wall time. Peak RSS is the native worker high water for a single binding and excludes Python. The largest arena is the combined value and adjoint storage for one local plan. [Trials](trials.csv).

| Wires | Depth | Seed | Build | Compile ms | First wall ms | Reused ms | Peak RSS MiB | Largest arena MiB |
|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 10 | 4 | 311 | before | 0.880 | 40.600 | 31.462 | 20.922 | 10.193 |
| 10 | 4 | 311 | after | 1.357 | 11.829 | 4.262 | 4.641 | 0.871 |
| 4096 | 2 | 311 | before | 0.216 | 9.559 | 0.100 | 3.141 | 0.023 |
| 4096 | 2 | 311 | after | 0.272 | 10.435 | 0.105 | 3.250 | 0.023 |
| 4096 | 3 | 311 | before | 1.128 | 16.958 | 1.560 | 3.969 | 0.165 |
| 4096 | 3 | 311 | after | 1.316 | 16.811 | 1.476 | 4.312 | 0.165 |
| 4096 | 4 | 311 | before | 16.543 | 245.587 | 187.953 | 64.172 | 11.557 |
| 4096 | 4 | 311 | after | 45.292 | 133.228 | 51.487 | 16.766 | 3.768 |
| 128 | 4 | 311 | after | 340.549 | 1779.612 | 1410.968 | 131.531 | 30.872 |
| 128 | 4 | 809 | after | 270.476 | 1734.652 | — | 190.234 | 31.562 |

At depth four the 4,096-wire first evaluation is 1.84× faster and a new binding is 3.65× faster. The largest number of variables visited together falls from 18 to 16. Planning spends more time comparing orders. The shallow controls show small changes, including an increase in first wall time at depth two. The earlier build declined both 128-wire depth-four graphs in the table, so there is no full baseline time for those rows. Their process high water of 132–190 MiB warrants allocation profiling. Each local call creates fresh numerical arenas and the worker retains all the plans. Reusing numerical buffers across plans is a candidate for measurement.

## Checks and remaining boundary

The [reference](../torch_reference.py) numbers variables forward in time, uses ZZ spin phases up to a global phase, combines the two final mixers with their measured Z operators, contracts with torch.einsum in complex128, and differentiates using PyTorch 2.6.0 autograd. It has a separate planner and can sum explicit assignments. It uses the same Python neighborhood definition as earlier experiments. It checks every original template before the second relabeling step. Dense full-register tangents independently check the neighborhood reduction on ten wires. The two angle vectors are the original vector and its first perturbation in [points](../network_sweep.py). Seed 809 uses the original vector only.

| Wires | Seed | Bindings | Original templates per binding | Max local error, any output | Max total cut error | Max total derivative error |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 311 | 2 | 11 | 1.45e-15 | 2.31e-14 | 8.89e-15 |
| 128 | 311 | 2 | 192 | 5.31e-15 | 2.14e-13 | 4.13e-13 |
| 4,096 | 311 | 2 | 386 | 4.67e-15 | 1.19e-11 | 3.05e-11 |
| 128 | 809 | 1 | 192 | 5.31e-15 | 1.99e-13 | 3.98e-13 |

At the original binding the 4,096-wire expected cut is 3,997.996178839875 out of 6,144 edges. [Aggregate results](checks.csv) include every derivative. [Reference data](references) record each local output. All 469 core tests passed with all features. A new test forces two and four assignments, including odd phases and observables that disable complement symmetry. A 46-wire cyclic term from seed 311 exercises the real planner against a stored independent gradient. All four parity integration tests also passed in WebAssembly under Node, and the API documentation example passed. Clippy reports 18 existing library warnings.

[Admission](admission.csv) covers eight 128-wire seeds. Seeds 53, 197, 701 and 997 informed planner development alongside 311. Seeds 809, 1209 and 1210 were checked after selecting the rule. Seven graphs fit in full. Seed 1209 has one remaining refusal among 192 terms, down from 117. Only seeds 311 and 809 have complete independently checked evaluations. A refusal is reported explicitly and no partial objective is returned as a complete one. The budget survey at depth five in the previous report describes the earlier order.

## Replay

From the maxcut benchmark directory run `python depth_four.py build /tmp/after`. In a disposable copy of the same checkout apply [the reverse patch](baseline.patch) from the repository root and build the previous worker to /tmp/before. From the candidate benchmark directory run `python depth_four.py /tmp/depth4 /tmp/before/worker /tmp/after/worker` with NumPy and PyTorch. A fresh output directory regenerates all references. Existing reference files are reused after checking the ordered counts and widths. The script needs the cached Rust dependencies. Use `python check_wasm.py` for the portable checks.

[Allocation profile, reusable workspace and packed index maps](../workspace/README.md). To replay this older comparison from the new checkout, restore its starting point with the two workspace reverse patches as described there.
