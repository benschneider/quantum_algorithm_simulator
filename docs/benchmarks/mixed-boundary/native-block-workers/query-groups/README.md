# Parallel groups of amplitude queries

On native builds, the block evaluator can process independent groups of basis addresses concurrently. Each group contains the requests that share one streamed tensor. All groups share a table of retained tensors indexed by the address bits on which each tensor depends. The first worker to need an entry computes it once. Each group runs its contractions sequentially and writes answers back in request order.

The number of simultaneous groups is limited by the worker pool and the estimated live tensor storage per traversal. The calculation reserves the planner's full 32 MiB cache allowance out of its 64 MiB live-tensor budget, then charges each concurrent traversal for its peak intermediates and streamed tensor. These are tensor-storage estimates. Process RSS includes allocator and kernel overhead. A single group or insufficient headroom uses the existing within-contraction implementation. Small kernels and WebAssembly retain sequential execution. [Evaluator](../../../../../crates/quantsim_core/src/core/compact/blocks/evaluate/queries.rs)

## Matched 22-qubit benchmarks

All circuits have 324 gates and the same 256 scattered amplitude addresses. Each entry is the median of four fresh native release processes on the ten-core M1 Max. The lookup timer covers selection, preparation, and readout. Old and new workers ran in shuffled orders followed by their reverses. RSS is the process high-water mark.

| Layout | Seed | 4 workers, old → new (ms) | 10 workers, old → new (ms) | 10 workers, old → new peak RSS (MiB) |
|---|---:|---:|---:|---:|
| Original | 53 | 40.0 → 14.6 | 45.6 → 11.0 | 34.1 → 37.4 |
| Original | 197 | 75.6 → 47.0 | 94.3 → 32.8 | 31.5 → 39.6 |
| Original | 311 | 78.9 → 56.5 | 117.5 → 38.3 | 16.5 → 34.0 |
| Random layers | 701 | 91.9 → 82.7 | 127.6 → 81.9 | 30.7 → 45.5 |
| Random layers | 809 | 89.7 → 57.9 | 111.1 → 37.7 | 24.6 → 36.4 |
| Random layers | 997 | 125.9 → 81.3 | 135.1 → 53.3 | 35.7 → 52.9 |
| Fully shuffled | 701 | 284.9 → 282.1 | 211.4 → 209.8 | 97.5 → 97.7 |
| Fully shuffled | 809 | 240.6 → 240.4 | 182.1 → 192.3 | 133.7 → 133.6 |
| Fully shuffled | 997 | 85.4 → 83.3 | 67.0 → 67.4 | 65.6 → 65.6 |

The six block-eligible circuits improved at both four and ten workers. Both versions selected Compact on all three fully shuffled circuits. On the two oversubscription controls, original 311 went from 622.8 to 40.0 ms and layers 701 went from 586.1 to 84.6 ms at 128 software workers. The corresponding ten-worker times were 38.3 and 81.9 ms. [All trials, including one-worker controls](trials.csv)

## Work and accuracy checks

A separate instrumented build measured actual per-merge contractions and cache hits at 1, 4, 10 and 128 workers. All four counts reproduced the pre-change per-merge digests on the three original seeds. Seed 311 takes 1,351 contractions and 269,385,696 complex multiply-accumulates at each size. Its 63 projected-address groups ran in seven chunks at both 10 and 128 workers. The other trees offered different amounts of concurrency. At 128 workers, seeds 53 and 197 exposed 86 and 26 chunks respectively. Those are schedulable chunks on this input, independent of how many physical cores execute them. [Work counts](work-counts.csv) · [Baseline counts](../work-counts.csv)

All 208 timed batches matched the previous worker byte for byte, including output order. Qulacs independently checked all 2,304 circuit/address pairs. Maximum absolute error was 1.16 × 10⁻¹⁷ on blocks and 9.66 × 10⁻¹⁰ on the compact fallback. For each original circuit at four and ten workers, a lookup followed by sampling the authored circuit reproduced the historical 256 ordered shots for each of three RNG seeds. [18 ordered shot streams](shots.csv)

To replay, use the benchmark's Qulacs Python environment and two release builds of the public native lookup worker. Save the first binary before changing the evaluator. The historical baseline can also be exercised in a copy of the current source by bypassing the call to `queries::batch` in `evaluate` and falling through to the existing tiled kernel.

```sh
python docs/benchmarks/mixed-boundary/block_query_groups.py /path/to/before/worker /path/to/after/worker /tmp/query-group-results
python docs/benchmarks/mixed-boundary/native_block_work.py --workers 1 4 10 128 --output /tmp/query-group-results/work-counts.csv
```
