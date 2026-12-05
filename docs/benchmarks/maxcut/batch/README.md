# Independent parity observables within a shared buffer allowance

December 5, 2026. The [five-layer experiment](../five/README.md) took about 1.4 seconds to evaluate 411 independent local circuits at each new binding. We examined two options, sharing partial contractions and running the circuits concurrently. The [new batch API](../../../../crates/quantsim_core/src/core/parity_network/batch.rs) evaluates arbitrary lists of admitted parity plans with a common parameter count. It leaves the serial solver, planner limits and automatic dispatcher unchanged. The benchmark driver also compiles the plans independently on the same native thread pool. WebAssembly executes the batch sequentially.

## How much work repeats

The [profile](duplicates.csv) assigns each leaf an identity from its gate type, slot, scale bits, length and conditioned parity. A contraction identity includes its state count, ordered input identities and complete index increments. The keys omit wire names and absolute buffer offsets. Equal keys compute the same expression at every binding. This check can miss equivalent expressions with permuted axes or different multiplication orders. The estimate covers one traversal, before any cost of collecting adjoints for shared expressions.

Across all explicit assignments of the 411 circuits, 155,581 contraction calls produce 28,993 distinct expressions. Although 81.4% of calls repeat, they account for only 8.50% of the 835,476,505 visits. Duplicates within one assignment account for 1.28%, between assignments of one plan for another 3.40%, and between plans for 3.81%. Retaining one value and one adjoint per entry for the expressions common to multiple plans would take 76.9 MiB before metadata. We left out a persistent cache. Alternate planning pilots also gave limited returns. Removing redundant edges from the elimination graph reduced visits by less than 2% with four candidates. Ranking pins from a preliminary order reduced visits by about 12% on the target graph. Neither change is included.

## Memory and scheduling

`ParityBatch::new(plans, workers, arena_budget_bytes)` borrows previously compiled plans. A budget below the largest single plan is rejected. For each plan, divide the allowance by its arena size and cap the number of concurrent lanes by the requested workers and the current Rayon pool. Group plans by that lane count. Within a group, assign the plans with the most input visits first to the least loaded lane. Each lane has room for the largest plan in its group. The same two arrays are repartitioned between groups, so the buffer requirement is the maximum over groups. Each lane receives disjoint mutable slices. The allowance applies to the combined value and adjoint arrays of the entire batch. It excludes the plans, result rows, small scratch arrays, thread stacks and runtime. Peak RSS measures the whole process separately.

`batch.evaluate(params)` returns an iterator over the value and all derivatives for each plan in the supplied order. The caller can sum them in exactly the same order as before. Each plan executes the original serial arithmetic. The schedule and result buffers are reusable across bindings. An invalid binding returns an error before exposing any result rows. The following valid call resets the active buffers. Compile-time concurrency in the benchmark is separate from the batch evaluation API. Both use the same Rayon pool.

## Measurements

Apple M1 Max, release, local 0.4.5 development tree. Three fresh processes per configuration, each with two different parameter settings on seed 311. A separate reversed-binding pass verifies local outputs for the second setting and is excluded from medians. All configurations use the same binary. Serial calls the existing shared workspace. One worker uses the new batch interface. Compile measures planning after extraction. Next measures the second evaluation with the schedule and buffers reused. Wall includes graph serialization, startup, extraction, planning, both evaluations, aggregation and reading outputs. [Individual trials](trials.csv).

| Wires | Layers | Workers | Allowance MiB | Arrays MiB | Compile ms | Next ms | Wall ms | Peak RSS MiB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | 5 | serial | 32 | 31.82 | 1906.96 | 1408.02 | 4920.46 | 99.39 |
| 4096 | 5 | 1 | 32 | 31.82 | 1907.26 | 1410.44 | 4923.63 | 99.56 |
| 4096 | 5 | 2 | 32 | 31.82 | 989.43 | 1211.78 | 3605.98 | 99.77 |
| 4096 | 5 | 4 | 32 | 31.97 | 532.19 | 1145.95 | 3010.89 | 100.75 |
| 4096 | 5 | 8 | 32 | 31.97 | 294.52 | 1130.75 | 2747.69 | 102.47 |
| 4096 | 5 | 2 | 64 | 63.63 | 987.22 | 721.88 | 2633.91 | 131.59 |
| 4096 | 5 | 4 | 64 | 63.63 | 523.36 | 603.35 | 1928.94 | 132.36 |
| 4096 | 5 | 8 | 64 | 63.94 | 291.61 | 568.78 | 1628.49 | 134.23 |
| 4096 | 5 | 4 | 128 | 127.26 | 523.44 | 362.45 | 1451.78 | 196.09 |
| 4096 | 5 | 8 | 128 | 127.98 | 300.91 | 301.14 | 1105.71 | 198.31 |
| 4096 | 5 | 8 | 256 | 254.53 | 285.66 | 191.10 | 886.68 | 324.86 |
| 128 | 4 | serial | 32 | 30.87 | 129.30 | 382.12 | 910.64 | 45.39 |
| 128 | 4 | 8 | 32 | 31.91 | 21.78 | 229.79 | 498.20 | 47.78 |
| 128 | 4 | 8 | 128 | 126.86 | 21.73 | 75.82 | 201.42 | 142.73 |
| 4096 | 4 | serial | 32 | 3.77 | 15.53 | 15.26 | 79.05 | 12.28 |
| 4096 | 4 | 8 | 32 | 30.14 | 3.46 | 2.80 | 41.89 | 40.42 |
| 4096 | 4 | 8 | 128 | 30.14 | 3.54 | 2.19 | 44.21 | 40.36 |

With eight workers the five-layer reused evaluation improves by 1.25× at 32 MiB, 2.48× at 64 MiB, 4.68× at 128 MiB and 7.37× at 256 MiB. At 32 MiB, 123 plans each require over 16 MiB. They account for 71.9% of visits and run sequentially in the current grouping. Compilation is already parallel and brings the wall improvement to 1.79× at this allowance. At 128 MiB the two-binding wall improvement is 4.45×. At 256 MiB it is 5.55×, with about 325 MiB peak RSS. The [four-layer controls](../five/controls.csv) have different size distributions. At 4,096 wires the largest four-layer plan is 3.77 MiB, so eight lanes fit within 32 MiB. Increasing the allowance leaves both the schedule and allocation unchanged. Small timing differences for these cases illustrate measurement variation.

## Verification and replay

All 68 processes matched the serial binary64 digests recorded before the change. Each digest covers every original local value and derivative at the first setting and both totals. Reversing the bindings verifies every local output at the second setting. The [five-layer references](../five/README.md) cover all 411 representatives and all ten derivatives with independent PyTorch contractions and autograd. The batch harness rechecks the permutations that map all 1,938 original keys to those representatives. It verifies that the combined numerical allocation stays within the requested allowance. All 476 core tests with all features, 16 documentation tests and nine parity integration tests under Node WebAssembly passed. The new regression checks uneven jobs, ordering, exact budget boundaries, worker limits, mismatched parameter counts, an empty batch and reuse after invalid and overflowing angles. Clippy retains 18 existing warnings outside the parity solver. No editor, dispatch or deployment changes were made. A batch still requires each individual plan to be admitted.

From the parent directory run the following. The batch driver requires NumPy and cached Rust dependencies. The profile builds an instrumented copy in a temporary directory. To replay the preceding experiment in a disposable checkout, apply [the reverse patch](baseline.patch) before its own reverse patch. The ordinary worker build requires no batch API.

```sh
python batch_sweep.py build /tmp/batch
python batch_sweep.py trials /tmp/batch/worker
python duplicate_profile.py /tmp/lifetimes.csv
python check_wasm.py
```

## Next memory experiment

The [lifetime profile](lifetimes.csv) counts the complex entries required by a proposed single-array reverse pass. Each input has one consumer. Immediately after reversing that consumer the input value is no longer needed and its adjoint can replace it. One possible implementation stores temporary derivatives of the current inputs just past the current output, in space released when later steps finished. The bound is the maximum of the full forward array and the end offset of each output plus the combined sizes of its inputs. The profile checks the single-consumer condition and counts full input sizes even for fixed axes. The largest projected array is 17.81 MiB, compared with 31.82 MiB today. Only 28 plans would exceed 16 MiB, accounting for 21.1% of visits. The remaining question is how much extra copying and indexing cost during the reverse traversal. This is a storage estimate. The timing table above uses separate value and adjoint arrays.
