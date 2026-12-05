# Random gate layouts and oversubscribed workers

On this M1 Max, the indexed-amplitude selector chose blocks on all three random layered circuits and the compact fallback on all three fully shuffled circuits. All had 22 qubits, 324 gates and the same 256 scattered queries. Four timings per cell gave these medians in milliseconds. Peak RSS compares the fastest of the tested configurations for each method.

| Gate layout | Seed | Automatic method | Auto, 4 workers | Dense, 4 workers | Auto, 10 workers | Dense, 10 workers | Peak RSS, best auto / best dense (MiB) |
|---|---:|---|---:|---:|---:|---:|---:|
| Original control | 311 | Blocks | 80.9 | 387.8 | 120.2 | 221.6 | 13.6 / 83.7 |
| Layers | 701 | Blocks | 99.3 | 441.0 | 125.1 | 246.3 | 29.5 / 51.6 |
| Layers | 809 | Blocks | 92.9 | 435.3 | 113.7 | 244.8 | 24.1 / 51.6 |
| Layers | 997 | Blocks | 121.2 | 429.3 | 142.2 | 250.8 | 34.7 / 51.6 |
| Shuffled | 701 | Compact | 283.4 | 431.5 | 204.6 | 239.7 | 97.5 / 51.6 |
| Shuffled | 809 | Compact | 239.0 | 440.1 | 174.8 | 256.8 | 131.7 / 51.6 |
| Shuffled | 997 | Compact | 86.4 | 431.0 | 68.3 | 242.4 | 65.7 / 51.6 |

Each new circuit starts in the zero state. For a given seed both layouts share the gate inventory and rotation angles (22 H, 6 T, 110 Ry, 110 Rz and 76 CNOT). The layered layout distributes single-qubit gates over seven rounds, each followed by a newly shuffled matching of long-range wire pairs. The shuffled layout randomizes every gate position and draws each target or ordered pair independently. It can place gates on wires still in their initial state. The original control retains its Clifford and phase prefix and uses the previously benchmarked affine-to-dense handoff. Dense runs the new circuits from their initial state. These comparisons include each path's own preparation and final indexed readout.

## More software workers than cores

This host has eight performance cores and two efficiency cores. The test verified the Rayon pool sizes, ran one release process at a time, and shuffled then reversed each timing order twice. The 32- and 128-worker settings exercise time sharing.

| Circuit | Method | 4 workers | 10 workers | 32 workers | 128 workers |
|---|---|---:|---:|---:|---:|
| Original 311 | Blocks | 80.9 ms | 120.2 ms | 202.0 ms | 628.1 ms |
| Original 311 | Dense | 387.8 ms | 221.6 ms | 282.0 ms | 498.1 ms |
| Layers 701 | Blocks | 99.3 ms | 125.1 ms | 168.4 ms | 588.0 ms |
| Layers 701 | Dense | 441.0 ms | 246.3 ms | 294.6 ms | 563.1 ms |

At 128 workers the whole-process CPU time divided by wall time was 9.1–9.3 across these four configurations. Original 311 consistently favored dense at that setting. Individual timings overlapped on layers 701 (blocks 566–603 ms, dense 560–615 ms). Each engine achieved a shorter time with a smaller pool. Actual throughput, cache capacity and bandwidth on a 128-core CPU remain unmeasured.

Qulacs supplied an independent reference for every sampled complex amplitude including phase. The maximum absolute errors over all seven circuits were 1.16 × 10⁻¹⁷ for blocks, 9.66 × 10⁻¹⁰ for compact and 1.64 × 10⁻⁹ for dense. All 144 batches were byte-identical across repetitions and worker counts within each circuit and route. The experiment measured indexed amplitudes only. [Measurements including peak RSS and CPU use](random-scaling.csv) · [Reproduction driver](../random_block_scaling.py)

Run `python docs/benchmarks/mixed-boundary/random_block_scaling.py` in the benchmark Qulacs environment.
