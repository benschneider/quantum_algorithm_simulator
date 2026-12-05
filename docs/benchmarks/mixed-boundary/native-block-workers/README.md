# Worker scaling for native blocks and dense evolution

The [parallel query-group benchmark](query-groups/README.md) compares the current native evaluator with the within-contraction tiling measured below. Its work audit checks the same contraction and cache-hit counts.

The [extended worker sweep](wide-pools/README.md) checks whether dense overtakes blocks at the host's full core count and when multiple workers share each core.

The [random-layout sweep](random-scaling.md) compares layered and fully shuffled non-Clifford circuits and tests two circuits at 128 software workers.

The [Stim comparison](stim-prefix.md) measures tableau preparation and amplitude readout on the Clifford prefix shared by both engines.

Each circuit has 22 qubits, 324 gates and five mixed rounds. Both routes return the same 256 scattered basis amplitudes. The public Rust lookup remaps the eleven terminal CNOTs before selecting blocks. The dense reference exports the Clifford-plus-phase prefix to a complex f32 statevector and evolves the authored suffix. [Previous one-worker block profile](../native-block-key-reuse/README.md)

## Runtime and peak memory

Cells give median **milliseconds / peak MiB**. Speedup at eight is the one-worker time divided by the eight-worker time for that route.

| Circuit seed | Method | 1 worker | 2 workers | 4 workers | 8 workers | Speedup at 8 |
|---:|---|---:|---:|---:|---:|---:|
| 53 | Blocks | 44.8 / 33.4 | 41.9 / 33.8 | 39.1 / 33.9 | 43.6 / 34.0 | 1.03× |
| 53 | Dense | 1374.8 / 83.0 | 713.4 / 83.3 | 386.2 / 83.4 | 234.9 / 83.6 | 5.85× |
| 197 | Blocks | 148.7 / 30.4 | 96.8 / 30.6 | 74.9 / 30.8 | 84.4 / 31.3 | 1.76× |
| 197 | Dense | 1396.6 / 83.1 | 711.4 / 83.3 | 388.0 / 83.4 | 256.8 / 83.6 | 5.44× |
| 311 | Blocks | 160.2 / 12.7 | 96.3 / 12.8 | 79.6 / 13.5 | 105.0 / 15.3 | 1.53× |
| 311 | Dense | 1385.7 / 83.1 | 714.3 / 83.3 | 386.5 / 83.4 | 235.0 / 83.6 | 5.90× |

Four workers gave the shortest block time on all three circuits. Seed 311 went from 160.2 ms at one worker to 79.6 ms at four, with peak RSS rising from 12.7 to 13.5 MiB. At eight workers it used more CPU and memory and took 105.0 ms. For the same seed, the median whole-process CPU/wall ratio increased from 2.54 at four workers to 4.15 at eight. Dense benefited from all eight workers on each fixture. These crossovers describe this host and these circuit and query shapes.

The native evaluator keeps the contraction tree, query traversal and intermediate cache shared. Inside large matrix products workers write disjoint output tiles, each using the full contracted dimension. Large operand layout conversions also split into disjoint output ranges. Small kernels and WebAssembly use the sequential implementation. [Kernel](../../../../crates/quantsim_core/src/core/compact/blocks/evaluate.rs)

A separate instrumented build counted actual contractions, cache hits and complex multiply-accumulates. Each of the four pool sizes produced the same counts at every merge of each circuit. Seed 53 needed 1,208 contractions, seed 197 needed 1,462, and seed 311 needed 1,351. For seed 311 the number of matrix multiplication calls rose from 887 to 3,900 tiles at eight workers while the arithmetic count for those calls stayed at 269,306,880 complex multiply-accumulates. Traversal and tensor reuse therefore survived tiling intact. [Work counts](work-counts.csv) · [Reproducible audit](../native_block_work.py)

## Measurement

Each cell is the median of four fresh release processes on the benchmark M1 Max. The Rayon pool size was checked at 1, 2, 4 and 8. Each seed ran two shuffled orders of all eight route/worker combinations, each followed by its reverse. Every combination therefore has the same average position in the run order. The first seed also received one warmup per route. The lookup timer starts after parsing the fixture and queries and stops after computing the last amplitude. It includes preparation, selection and evolution or contraction. Peak RSS is the operating system's high-water mark for the individual process. CPU time divided by wall time covers the full child lifetime, including startup and output. The Qulacs oracle and seeded sampling ran separately from the timing and memory measurements. [Driver](../native_block_workers.py) · [Raw measurements](trials.csv)

Qulacs 0.6.14 evolved all authored gates and supplied complex128 amplitudes including global phase. Every timed result was compared against Qulacs and the same route's one-worker output. For each circuit, route and worker count, the shot check used RNG seeds 42, 159 and 1027 and 256 ordered shots per seed. Following a block lookup the native worker samples the authored grouped circuit. Dense uses its seeded probability sampler after the same affine handoff used in the timed run. Each route has its own one-worker reference sequence. [Ordered shot digests](shots.csv) · [Historical grouped reference](../terminal-shot-reference.csv)

All 96 timed batches matched their own route's one-worker bytes. Across 768 distinct circuit/address pairs the largest absolute complex-amplitude error against Qulacs was 5.36e-18 for blocks and 7.89e-10 for dense. At each of the four worker counts the grouped sampler reproduced the 2,304 ordered historical shots byte for byte, and the dense sampler reproduced its own one-worker stream. The two sampling checks cover 9,216 shot positions per route, including the one-worker controls.

Run from the repository root in the benchmark Qulacs environment. The optional `--before-shots DIR` checks the saved raw grouped shots in files `b53`, `b197` and `b311` in addition to their stored digests.

```sh
python docs/benchmarks/mixed-boundary/native_block_workers.py
python docs/benchmarks/mixed-boundary/native_block_work.py
```
