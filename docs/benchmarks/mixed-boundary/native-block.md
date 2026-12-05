# Native block selection for indexed amplitudes

The [seed 311 profile and follow-up benchmark](native-block-key-reuse/README.md) measure how much time and memory can be saved by grouping queries that share an intermediate tensor.

The public Rust batch lookup receives the complete authored circuit and all 256 requested basis addresses. It maps the eleven terminal CNOTs into those addresses before choosing how to evaluate the remaining 313 gates. The dense reference expands the affine preparation into a complex f32 state and evolves the complete suffix with eight workers.

| Circuit seed | Native auto, 1 worker | Dense, 8 workers | Dense time / auto time | Peak RSS, auto / dense |
|---:|---:|---:|---:|---:|
| 53 | 44.38 ms | 237.70 ms | 5.36× | 33.2 / 83.6 MiB |
| 197 | 171.86 ms | 248.08 ms | 1.44× | 30.6 / 83.6 MiB |
| 311 | 260.40 ms | 236.08 ms | 0.91× | 12.6 / 83.6 MiB |

Automatic selection chose blocks in all twelve timed runs. On seed 311 the block calculation took 10.3% longer than eight-worker dense while reducing median peak RSS by 71 MiB. On this machine, the previous one-worker native grouped medians for the same queries were 1,558, 1,639 and 1,625 ms, respectively, measured in a separate run. [Raw native and dense trials](native-block-trials.csv) · [Previous grouped trials](terminal-native-trials.csv)

## Measurement

The three 22-qubit fixtures use five mixed rounds, 324 gates and the same scattered batch as the [terminal permutation experiment](terminal-remap.md). Each reported time covers one end-to-end lookup batch. This includes automatic planning and contraction for blocks, or affine preparation, export, evolution and lookup for dense. The clock excludes input parsing, process startup, output-file writing and independent verification. Peak RSS is the high-water mark of each timed process.

Four fresh processes ran per method and circuit on an Apple M1 Max with 32 GB of RAM, alternating the order within each circuit. The first circuit received one untimed warmup of each binary. The automatic route used one worker, and the dense reference used eight. Both were linked to the same release build. [Benchmark driver](native_block_trials.py) · [Public API worker](native_block_lookup.rs)

Qulacs 0.6.14 computed physical complex128 amplitudes from each complete circuit. Across the 768 addresses the largest absolute complex error was 5.36e-18 for native blocks and 7.89e-10 for eight-worker dense. Shot checks sampled the same authored circuit after the batch call, using 256 shots for each of seeds 42, 159 and 1027. All 2,304 ordered addresses matched the pre-integration shot files byte for byte. The replay checks all nine ordered output digests against the saved reference. [Shot checks](native-block-shots.csv) · [Reference digests](terminal-shot-reference.csv)

Run the benchmark using the Qulacs environment from the repository root.

```sh
python docs/benchmarks/mixed-boundary/native_block_trials.py
```
