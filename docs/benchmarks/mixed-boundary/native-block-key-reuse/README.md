# Reusing one tensor across amplitude queries

On the 22-qubit, five-round circuit at seed 311, the largest block multiplication depends on just six bits of the remapped address. The 256 scattered addresses project to 63 distinct values for those bits. Keeping all 63 results would take 63 MiB for this tensor alone. Evaluating requests in groups reuses the same 1 MiB slot and writes each amplitude back to its requested position.

The planner considers one subtree where a full cache is too expensive or has lower priority. It estimates how many repeated contractions a grouped traversal saves, prices the sort, and checks that the extra entry fits both the remaining cache allowance and the live tensor budget. The previous tree scoring and solver crossover still apply. [Planner](../../../../crates/quantsim_core/src/core/compact/blocks/plan.rs) · [Lookup](../../../../crates/quantsim_core/src/core/compact/blocks/evaluate.rs)

## Seed 311 profile

Four fresh, instrumented native processes ran after a warmup using one worker. Timers around each contraction separate packing from kernel execution. The kernel time includes allocating its output and any packing internal to matrix multiplication. Residual evaluation time includes cache lookups and traversal. Benchmarks below use uninstrumented builds.

The largest multiplication combined a 16 × 16 matrix with a 16 × 4,096 matrix. Before reuse this took 113.5 ms of kernel time plus 20.3 ms for layout conversion. Only 63 of its 256 executions were needed. The other two large multiplications still ran 256 times. [Baseline stage measurements](../native-block-profile-311.csv) · [Baseline per-shape measurements](../native-block-profile-shapes.csv)

| Instrumented stage, median | Before | After |
|---|---:|---:|
| Network construction and grouped cost estimate | 0.05 ms | 0.05 ms |
| Plan search | 10.7 ms | 11.3 ms |
| Operand layout conversion | 49.4 ms | 36.1 ms |
| Contraction kernels | 199.5 ms | 116.5 ms |
| Other evaluation | 0.64 ms | 0.49 ms |
| Complete lookup including instrumentation | 261.3 ms | 165.4 ms |

The updated run recorded 193 hits on that single entry and 1,351 total contractions, down from 1,544. Each timer has its own median. [Updated stages](../native-block-profile-after-311.csv) · [Updated per-shape measurements](../native-block-profile-after-shapes.csv)

## Matched benchmark

Each seed has 22 qubits and 324 authored gates. The block solver remaps the eleven terminal CNOTs, plans the remaining 313 gates and returns 256 amplitudes. The dense reference evolves the authored circuit with its affine-to-dense handoff. Both native block binaries ran with one worker on the same M1 Max. The dense reference used eight. Six fresh processes per route and seed cover all six execution orders. Times include planning through lookup. Peak RSS is the median process high-water mark. [Raw timings](native-block-trials.csv)

| Circuit seed | Blocks before | Blocks after | Dense, 8 workers | Dense time / after | Peak MiB, before / after / dense |
|---:|---:|---:|---:|---:|---:|
| 53 | 44.85 ms | 45.04 ms | 237.80 ms | 5.28× | 33.34 / 33.57 / 83.61 |
| 197 | 158.95 ms | 147.11 ms | 234.32 ms | 1.59× | 29.71 / 29.36 / 83.60 |
| 311 | 260.62 ms | 160.09 ms | 234.89 ms | 1.47× | 12.66 / 12.74 / 83.60 |

Seed 311 took 38.6% less time and used 0.08 MiB more peak RSS than the previous block implementation. Seed 197 took 7.4% less time. The seed 53 medians were within 0.2 ms. All eighteen updated native runs selected blocks.

Qulacs evaluated the three full circuits with complex128 amplitudes. The saved native worker and the updated worker returned identical amplitude bytes on every matched trial. After the updated lookup, sampling the full authored circuit at seeds 42, 159 and 1027 reproduced all 2,304 ordered shots byte for byte. [Amplitude comparisons](native-block-pairs.csv) · [Shot checks](native-block-shots.csv)

Across 768 queried addresses, the maximum absolute complex-amplitude errors against Qulacs were 5.36e-18 for native blocks and 7.89e-10 for dense. The comparison includes global phase.

To replay from the repository root with the benchmark's Qulacs Python environment, supply a saved pre-change `native_block_lookup.rs` worker. Omitting `--before-worker` runs the current implementation and dense. `--before-shots DIR` additionally checks the original raw shot files when available. The stored digest reference is always checked.

```sh
python docs/benchmarks/mixed-boundary/native_block_trials.py /tmp/quantsim-block-results --before-worker /path/to/previous/worker
```

For a stage profile, apply the matching [baseline timer patch](../native-block-profile-timers.patch) or [updated timer patch](../native-block-profile-after-timers.patch) in a disposable checkout. Run the following from its repository root. The native records are the warmup, four measured lookups and one shot check, in that order.

```sh
PYTHONPATH=docs/benchmarks/mixed-boundary python -c 'from pathlib import Path; import native_block_trials as b; b.SEEDS = (311,); b.main(Path("/tmp/quantsim-block-stages"), None)' 2> /tmp/quantsim-block-stages.log
```
