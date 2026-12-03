# Repeated measurements of a 22-qubit grouped state

On the Apple M1 Max, 16 batches of 256 shots from one prepared state took **129.87 ms** with the ordered scan and **18.53 ms** with cumulative probability checkpoints every 4,096 entries. Including preparation, the workload took **587.9 / 479.0 ms**. The first batch includes the index build. [Timing trials](timings.csv)

## Matched timings

December 3, 2026. Each cell gives median before / after over seven independent fresh processes per build and batch count. Each process reads the same 22-qubit, eight-round long-range Rx/Ry/CX fixture (base seed 53, 264 gates), invokes the automatic compact prefix once with eight Rayon workers, and samples the resulting grouped state. Each batch uses 256 shots and seed 42 plus the zero-based batch number. The sampler runs on the calling thread. Batch counts rotate between trials and the order of the two builds alternates. [Worker](worker.rs) · [Driver](run.py)

| Batches | First batch, ms | Mean later batch, ms | All sampling, ms | Sampling speedup | Prepare and sample, ms | Peak process RSS, MiB |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 8.23 / 4.99 | — | 8.23 / 4.99 | 1.65× | 468.57 / 464.79 | 83.27 / 83.27 |
| 4 | 8.27 / 4.98 | 8.10 / 0.89 | 32.57 / 7.63 | 4.27× | 496.49 / 467.05 | 83.30 / 83.31 |
| 16 | 8.25 / 4.97 | 8.11 / 0.90 | 129.87 / 18.53 | 7.01× | 587.95 / 479.01 | 83.31 / 83.31 |

The preparation and sampling column sums the public evolution call and public sampling calls. Input parsing, evidence serialization and output comparison are outside these timers. RSS covers the entire worker, including a preallocated verification buffer holding 16 bytes per shot. The raw file also records whole-process time. The mean later batch is calculated per process before taking its median.

## Memory and correctness

Separate allocation-counted workers recorded net retained heap after dropping the returned shots, and the maximum additional live heap during all sampling batches. The baseline is the live requested heap after evolution and preallocation of the evidence and timing buffers. Fresh native release builds without the allocation meter produced the runtime table. The 4,194,304-entry complex128 factor needs 1,024 cumulative endpoints, totaling 8,192 bytes plus index metadata. [Allocation trials](allocations.csv)

| Batches | Retained bytes, before / after | Peak additional bytes, before / after |
|---:|---:|---:|
| 1 | 0 / 8,320 | 8,192 / 16,512 |
| 4 | 0 / 8,320 | 8,192 / 16,512 |
| 16 | 0 / 8,320 | 8,192 / 16,512 |

Each timed pair produced byte-identical ordered shot words. Across circuit seeds 53, 103 and 197, each build also reproduced all **12,288 ordered shots**, with packed and wide public sampling APIs agreeing on every word. These checks use seeds 42–57 on each circuit. [Circuit digests and output hashes](checks.csv)

## Replay

Use macOS with a populated offline Cargo cache. Build from a checkout containing the checkpoint implementation. The baseline uses the pre-checkpoint working core, including the preceding grouped evolution optimization. The compressed patch reconstructs that core from the local v0.4.5 tag. The fixture archive lives beside the [grouped evolution report](../grouped-norm-split/README.md).

From the repository root, run the following commands in a separate checkout. The driver writes new evidence under `target`.

```sh
bench=docs/benchmarks/grouped-cdf
frozen=target/grouped-cdf-bench/frozen
mkdir -p "$frozen"
git archive v0.4.5 crates/quantsim_core | tar -x -C "$frozen"
gzip -dc "$bench/pre-index.patch.gz" | patch -s -d "$frozen" -p1
tar -xzf docs/benchmarks/grouped-norm-split/replay.tar.gz
python3 "$bench/build.py" before "$frozen/crates/quantsim_core"
python3 "$bench/build.py" after crates/quantsim_core
python3 "$bench/run.py" --output-dir target/grouped-cdf-bench/replay
```
