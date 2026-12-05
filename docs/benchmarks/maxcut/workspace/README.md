# Reusing numerical buffers across local circuits

December 5, 2026. The [depth-four solver](../depth-four/README.md) limits the pair of value and derivative arenas to 32 MiB per local circuit. The 128-qubit worker nevertheless reached 132–190 MiB RSS. The experiment below separates two changes to the opt-in solver. Neither changes contraction order, admission, the numerical precision or the automatic dispatcher.

## Where the memory went

The allocation diagnostic wraps Rust's system allocator and records requested bytes, peak live requested bytes and allocations of at least 1 MiB. A reallocation contributes its new size to cumulative requests. RSS is the operating system's process high water. The two figures count different things. On seed 311, the first evaluation requested 1.44 GB cumulatively across 192 local circuits. There were 280 allocations of at least 1 MiB. Peak live heap was about 46 MiB, including about 15 MiB retained after compilation. Seed 809 requested 1.55 GB with 268 large allocations and a similar live peak. The gap between live allocations and RSS is consistent with the allocator retaining pages across differently sized requests. We did not measure fragmentation directly.

**Workspace reuse.** The core now exposes `ParityWorkspace::for_plans` and `ParityPlan::evaluate_into`. Allocate space for the largest local plan once and provide a gradient slice. Each sequential evaluation clears the active range. A default workspace grows on demand, and an already prepared workspace can grow for a larger plan. Dropping it releases its buffers. Concurrent evaluators would need individual workspaces. The existing `evaluate` convenience method keeps its signature and allocates its own buffers. The benchmark uses one shared workspace by default. On both 128-wire graphs this makes two large allocations for the entire two-binding run. A diagnostic assertion verifies zero allocator requests inside each prepared packed evaluation. Aggregation and output still allocate small vectors.

**Packed index maps.** Each intermediate table used a separate vector of machine-word XOR masks per input. Now each elimination step stores one contiguous array of 32-bit indices. The first row holds the initial absolute offsets. The other rows give the signed increment to each input index when a bit in the joint assignment flips from zero to one and all lower bits clear. Negative increments use modular arithmetic. Every resulting index remains within its table, and the existing arena limit bounds indices below 2²⁰. This preserves the order of complex sums and products and reduces indirection. On seed 311 the requested heap retained after compilation fell from 15.64 MB to 9.36 MB. The largest numerical buffers stayed the same size. [Allocation records](allocations.csv) cover extraction, planning, workspace preparation and both evaluations.

## Paired runtime and RSS

Apple M1 Max, native release, one worker, local 0.4.5 development tree. Three fresh processes per configuration, rotating build order. Each process compiles the same plans and evaluates two distinct angle vectors. First and next evaluation times are measured in the worker after planning and include aggregation. The first includes preparing the shared workspace when used. Two-binding wall time includes writing the edge list and angles, worker launch, extraction, compilation, both evaluations and reading results. RSS is the native process peak over both bindings, excluding Python. Timed binaries have no allocator instrumentation. A reversed-binding verification pass is excluded from timing. We discarded an earlier timing sweep that overlapped compilation. [Individual trials](trials.csv) include shallow controls and all four configurations.

| Wires | Depth | Seed | Index map | Buffers | First ms | Next ms | Two-binding wall ms | Peak RSS MiB |
|---:|---:|---:|---|---|---:|---:|---:|---:|
| 128 | 4 | 311 | original | fresh | 1322.353 | 1333.196 | 3013.072 | 131.750 |
| 128 | 4 | 311 | original | shared | 1263.453 | 1259.486 | 2879.673 | 51.641 |
| 128 | 4 | 311 | packed | fresh | 1141.306 | 1131.966 | 2630.882 | 125.359 |
| 128 | 4 | 311 | packed | shared | 1078.920 | 1074.589 | 2508.925 | 45.484 |
| 128 | 4 | 809 | original | fresh | 1375.881 | 1344.984 | 3016.224 | 190.219 |
| 128 | 4 | 809 | original | shared | 1310.225 | 1302.560 | 2901.549 | 51.609 |
| 128 | 4 | 809 | packed | fresh | 1186.021 | 1162.167 | 2643.387 | 184.312 |
| 128 | 4 | 809 | packed | shared | 1119.533 | 1125.195 | 2536.182 | 45.391 |
| 4096 | 4 | 311 | original | fresh | 48.406 | 47.506 | 177.507 | 17.000 |
| 4096 | 4 | 311 | original | shared | 47.778 | 47.347 | 174.572 | 14.109 |
| 4096 | 4 | 311 | packed | fresh | 40.929 | 40.303 | 160.689 | 14.359 |
| 4096 | 4 | 311 | packed | shared | 40.212 | 40.100 | 160.032 | 12.172 |

The original-map comparison uses the updated API with the old mappings. Its fresh-buffer mode allocates numerical storage on each call as before. Switching buffers isolates the effect of reuse. Switching maps isolates the effect of packing. We also compared with the actual previous solver binary using [output digests](previous-digests.txt).

## Accuracy and remaining cost

Every local expectation and every derivative, plus the complete cut and gradient, had identical binary64 payloads across all four configurations and the previous solver. Reversing the two bindings ensures the worker exported local results for both. For depth four, independent complex128 PyTorch checks cover both bindings on both 128-wire graphs and the 4,096-wire graph, including a [new second vector for seed 809](128-4-809-1.csv). Maximum absolute discrepancies over all cases were 5.31e-15 per local output, 1.19e-11 for the total cut and 3.05e-11 for a total derivative. The wide references share the neighborhood definition. The previous report describes the independent full-state check at ten wires.

All 471 native core tests passed with all features. New tests compare every absolute index against its direct bit projection across 1,024 assignments with reordered axes, an omitted conditioned variable, a scalar and an offset near the arena limit. Workspace tests exercise empty plans, multiple parameter counts, changing sizes, failed calls and successful reuse with matching result bits. The five parity integration tests also passed under Node in WebAssembly, including the cyclic depth-four term. The API documentation example exercises the workspace. Clippy reports 18 pre-existing library warnings. No browser interaction, sampling or new admission is claimed.

The [instrumented bucket profile](buckets.csv) uses one separate run per graph. On seed 311 at 128 wires the forward traversal took 375 ms, reverse took 699 ms and other work took 32 ms. Two- and three-input steps accounted for 727 ms together across both traversals. Seed 809 shows a similar distribution. A direct product rule for small numbers of inputs could reduce arithmetic and indexing. This is a hypothesis for the next experiment. The previously declined seed 1209 term still needs a different plan.

## Replay

From the maxcut benchmark directory run `python workspace_sweep.py build /tmp/packed` and `python workspace_sweep.py meter /tmp/packed-meter`. In a disposable copy apply [original-map.patch](original-map.patch) from the repository root, then build into /tmp/original and /tmp/original-meter the same way. Run `python workspace_sweep.py trials /tmp/original/worker /tmp/packed/worker` and `python workspace_sweep.py allocation /tmp/original-meter/worker /tmp/packed-meter/worker` from the candidate directory. The original-map build used for the measurements preceded the diagnostic assertion, which only reads an atomic counter. The timed modes set PARITY_BUFFERS explicitly. See [the previous reference procedure](../depth-four/README.md) for generating independent values. To regenerate the second seed-809 vector run `python torch_reference.py 128 4 809 1`.

Apply [pre-workspace.patch](pre-workspace.patch) after original-map.patch in the disposable copy to recreate the previous solver and worker. Build its worker with `python depth_four.py build /tmp/previous` and run `python workspace_sweep.py digests /tmp/previous/worker` in the candidate directory. Compare the tokens with the matching trial rows on the same machine. This pair of patches also restores the starting point for the older depth-four reverse patch. `python bucket_profile.py` instruments a temporary source copy. `python check_wasm.py` runs the portable regression.

[Small products and current evaluation times](../products/README.md). Apply its reverse patch first to restore the starting point for this comparison.
