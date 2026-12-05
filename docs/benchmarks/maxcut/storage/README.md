# Reusing values as derivative storage

December 5, 2026. The [previous batch](../batch/README.md) needed 31.82 MiB for its largest plan. At a total allowance of 32 MiB, most of the work had to run one plan at a time. The [new layout](../../../../crates/quantsim_core/src/core/parity_network.rs) reduces the largest plan to 19.86 MiB, with the same elimination order, assignment count, intermediate shapes and arithmetic. It applies to serial and batched evaluation of weighted parity phases and X mixers. Production dispatch and admission checks are unchanged. The improvement concerns execution of already admitted plans.

## Why the overlap is safe

Each input table has a single consumer. During planning the first row of each index map holds producer IDs. After a schedule passes the resource checks, walk the buckets in forward order. Assign their input tables consecutive storage, with all inputs to a bucket together. Update each producer with its output position and each consumer with group-relative offsets. The sum of the group lengths plus the final scalar is exactly the original entry count N. No numerical table is moved at runtime.

Set S to the largest input group of any bucket with at least two inputs. Allocate one array of N + S complex entries. A table at offset x in the forward traversal has its adjoint at x + S. Capture the final scalar before writing the reverse seed. When reversing a bucket with inputs in [a, b), its output is at or above b, since its own consumer is later. For a product of multiple inputs, a + S ≥ b. Its input adjoints occupy [a + S, b + S), entirely above the values still needed by this step and all earlier steps. The incoming output adjoint is at or above b + S. Later input values are already dead. Initialize just the outgoing adjoint group and run the usual product derivative. For a single input the derivative of summation broadcasts the incoming adjoint and reads no forward input values, so it may overwrite them immediately. Empty groups need no outgoing storage. The two slices passed to the kernel are disjoint. Leaf adjoints remain at their shifted offsets until the gradient is accumulated in the original order.

S is smaller than N, so this layout cannot exceed the old two-array allocation. Arena size counts complex entries at 16 bytes each. It excludes plan metadata, small scratch arrays and result rows. The batch groups plans using their actual arena sizes, which can allow more concurrent evaluations with the same byte limit. The separate worker RSS measurement includes all resident memory. The planner still counts stored forward entries and total input visits against the same limits as before.

## Which layout to keep

The [five-layer profile](profile.csv) covers all 411 plans on seed 311. Allocating a shift for every input group would leave 55 plans exceeding 16 MiB. Excluding single-input groups leaves 47, down from 123 with separate value and derivative arrays. At a 32 MiB allowance those 47 plans account for 33.3% of visits, compared with 71.9% previously. The peak remains 19.86 MiB in both shifted variants. The [earlier estimate](../batch/lifetimes.csv) of 17.81 MiB assumed copying current inputs to released space, under a different layout.

A disposable implementation reached 17.81 MiB by copying each bucket's input values just above its output before writing the adjoints to the original locations. It used one relative index adjustment per factor. A [single-run pilot](pilot.txt) compared this to the shifted layout before the single-input refinement. Columns give workers, allowance in MiB, layout, largest plan in MiB and elapsed ms for a repeated binding. With one worker copying took 1,697 ms versus 1,391 ms with a shift. With eight workers sharing 32 MiB it took 953 versus 838 ms. The builds produced identical local rows in the pilot. Separate simulations of allocating adjoint groups in released gaps projected 19.81 MiB, or 19.75 MiB when allocating tables individually. These alternatives were not retained. The final measurements below compare the shifted layout against the original two-array solver.

## Measured runtime and RSS

Apple M1 Max, local 0.4.5 development builds, seed 311. Each fresh process evaluates two angle vectors. Three paired trials, with build order alternated, plus a reversed-binding check excluded from medians. One worker denotes the original serial API. Other rows use the batch evaluator. Next measures the second expectation and all derivatives after planning and buffer preparation. Wall includes serialization, launch, extraction, planning, both evaluations, aggregation and reading results. Arena measures the allocation for the entire schedule. Values in each pair are before / after. [Individual measurements](trials.csv).

| Wires | Layers | Workers | Allowance MiB | Arena MiB | Next ms | Wall ms | Peak RSS MiB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | 5 | 1 | 32 | 31.82 / 19.86 | 1408.20 / 1402.56 | 4919.75 / 4916.71 | 99.44 / 89.00 |
| 4096 | 5 | 8 | 32 | 31.97 / 31.97 | 1129.15 / 804.72 | 2757.23 / 2082.30 | 102.33 / 104.00 |
| 4096 | 5 | 8 | 64 | 63.94 / 63.85 | 572.20 / 346.70 | 1629.30 / 1192.92 | 134.36 / 135.86 |
| 4096 | 5 | 8 | 128 | 127.98 / 127.47 | 307.46 / 212.72 | 1110.29 / 932.66 | 198.67 / 199.55 |
| 4096 | 5 | 8 | 256 | 254.53 / 158.88 | 192.30 / 193.09 | 913.18 / 894.27 | 324.83 / 230.44 |
| 128 | 4 | 1 | 32 | 30.87 / 19.37 | 382.73 / 379.44 | 911.54 / 904.95 | 45.41 / 34.25 |
| 128 | 4 | 8 | 32 | 31.91 / 31.91 | 230.02 / 166.66 | 502.50 / 375.63 | 47.70 / 48.31 |
| 128 | 4 | 8 | 128 | 126.86 / 126.41 | 76.33 / 65.03 | 197.88 / 177.57 | 142.72 / 142.69 |
| 4096 | 4 | 1 | 32 | 3.77 / 2.20 | 15.12 / 15.36 | 77.60 / 78.11 | 12.30 / 11.11 |
| 4096 | 4 | 8 | 32 | 30.14 / 17.57 | 2.20 / 2.15 | 41.81 / 40.59 | 40.27 / 27.91 |
| 4096 | 4 | 8 | 128 | 30.14 / 17.57 | 3.56 / 2.73 | 43.66 / 41.56 | 40.41 / 28.09 |

At five layers serial runtime changes by less than 1%, and peak RSS falls by 10.4 MiB. With eight workers and 64 MiB of buffers, reuse is 1.65× faster and the two-binding wall time improves by 1.37×. At 32 and 128 MiB, reused evaluation improves by 1.40× and 1.45×. Peak RSS increases by about 1–2 MiB at these fixed allowances because the batch uses the savings for concurrency and carries some extra metadata. At 256 MiB both layouts already run all plans eight at a time. Runtime is similar, and RSS drops by 94.4 MiB. Four-layer controls include both a serial case with a small slowdown and a case that benefits from running more plans together. Differences in small timing samples have limited precision.

## Checks and next experiment

All 88 runs matched the saved binary64 digests, which cover the local results and both totals. A reversed-binding run checks every local result at the second setting. The five-layer data thus retain the [previous agreement with independent PyTorch autograd](../five/README.md) for all ten derivatives at both bindings. The script verifies the permutation certificates for all 1,938 original keys, the largest plan and the total batch allowance. The [existing tests](../../../../crates/quantsim_core/tests/parity_network.rs) include parameter sharing, errors and buffer reuse, uneven plans, cyclic terms, explicit assignments and WebAssembly. A new regression covers a zero shift for linear reductions and the empty product. All 477 core tests with all features, 16 documentation tests and ten parity tests under Node WebAssembly passed. Clippy reports the existing 18 warnings outside the parity solver.

Single-input steps consume 58,616,489 of the 149,491,830 forward entries across the 411 plans. The reverse step uses none of those input values. A further opportunity is to combine a producer with the single-input summation that immediately consumes its result in the contraction tree. The forward computation must preserve the original two successive pairwise sums, while the reverse pass can project the incoming adjoint directly to the producer. Measuring the indexing cost will determine how much of the storage saving translates to runtime.

## Replay

Build the worker from the parent directory with `python batch_sweep.py build /tmp/after`. In a disposable checkout, apply [the reverse patch](baseline.patch) to the core from the repository root and build the previous worker with the same command targeting /tmp/before. To replay the earlier experiments apply this patch before their reverse patches. With NumPy and the cached Rust dependencies run the following from the parent directory.

```sh
python batch_sweep.py compare /tmp/before/worker /tmp/after/worker
python duplicate_profile.py /tmp/lifetimes.csv /tmp/profile.csv
python check_wasm.py
```

The profiling script inspects the logical producer graph before applying the new layout. It leaves production sources untouched. The pilot used standalone builds and one repeated binding. The paired release runs use two distinct bindings.
