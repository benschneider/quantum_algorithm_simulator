# Scheduling independent circuit evaluations

The [bounded batch interface](bounded-batch.md) measures automatic solver selection and immediate readout on equal and uneven batches with one shared pool.

December 5, 2026, Apple M1 Max. The [15-wire comparison](early-pool.md) showed a possible 5% slowdown in a neighboring 16-wire control. We repeated the single-circuit comparison, then investigated how to distribute the same worker budget across a batch. These tests use the public grouped solver with the full resulting state for every circuit. The production solver and its selection rules stayed unchanged in this experiment.

## Checking the 16-wire result

The [repeat](pool-repeat.csv) compares the preceding and current builds at seeds 53, 197 and 311 in seven rounds, with 12 timed calls after a warmup per process. We shuffled cases and build order with seed 197. The eight-worker mixed case measured 3.570 → 3.508 ms, with 11 of 21 paired wins and a median paired time ratio of 0.990. At four workers it measured 2.653 → 2.617 ms, with eight paired wins and a median paired ratio of 1.006. The difference between these summaries illustrates the timing variation. The earlier 5% slowdown did not reproduce as a systematic effect. Four workers were consistently more useful than eight for single circuits at this width.

Two [pilots](pool-repeat-pilot.csv) changed scheduling inside the per-gate reduction. One executed the inner traversal serially when the outer pairs numbered at least one or two per worker. Another aligned each tile summary to 64 or 128 bytes to test sensitivity to shared cache lines. Each pilot used seed 311 for the real, mixed and matrix circuits, with four and eight workers, four shuffled rounds and eight timed evolutions per process. Neither approach reliably reduced elapsed time at eight workers. No experimental kernel was retained. A diagnostic count on the unmodified mixed fixture at eight workers found 91 of 109 fused updates had no tile predictions to repair.

## Eight independent circuits

The [batch worker](batch_workers.rs) builds eight circuits of the same family with different seeds. Each has a connected Ry/CX prefix and 150 further gates. All configurations return all eight final states in the original order. The notation A×B means A persistent pools with B threads each. Pools process a fixed round-robin assignment, with each pool evolving one circuit at a time. Shared runs a parallel iterator over the eight circuits on one eight-thread pool, allowing nested gate-level work. Serial uses a single thread. At 15 wires the pool of eight uses the sequential pair kernel for a single circuit. At 16 wires it can parallelize individual gates. No threads are pinned.

Each cell gives the median wall time in ms for a batch of eight and the maximum process peak RSS in MiB across three rounds. Pools and circuits are constructed before the warmup. The timer includes dispatch, evolution and collection of all states. The previous batch is dropped before starting each iteration. Export and shots are separate. Each process times four batches, or two at 18 wires. A verification round precedes the timing rounds. The [driver](compare_batch_workers.py) shuffles cases and policies each round. The [raw results](batch-workers.csv) also record CPU time from process user and system time over each measured batch. A value of zero for time in the verification round indicates no timed repetitions.

| Wires | Family | Serial | 1×8 | 2×4 | 4×2 | 8×1 | Shared |
|---:|---|---:|---:|---:|---:|---:|---:|
| 15 | matrix | 59.37 / 11.1 | 59.36 / 12.3 | 14.27 / 10.0 | 9.93 / 10.6 | 8.29 / 10.6 | 8.29 / 11.5 |
| 15 | mixed | 27.75 / 11.1 | 27.78 / 11.2 | 17.03 / 10.5 | 7.99 / 10.7 | 3.98 / 11.3 | 4.36 / 11.7 |
| 15 | real | 21.73 / 11.1 | 21.73 / 11.3 | 9.78 / 11.2 | 5.35 / 9.9 | 2.95 / 10.6 | 3.47 / 12.1 |
| 16 | matrix | 117.19 / 19.2 | 42.35 / 20.8 | 23.35 / 23.5 | 18.94 / 19.7 | 16.14 / 19.8 | 16.48 / 22.1 |
| 16 | mixed | 50.62 / 15.2 | 27.14 / 19.7 | 14.00 / 19.8 | 9.51 / 19.6 | 7.30 / 19.8 | 8.02 / 21.8 |
| 16 | real | 39.61 / 15.2 | 26.85 / 19.8 | 13.76 / 19.8 | 8.50 / 19.6 | 5.50 / 19.7 | 7.86 / 21.2 |
| 17 | matrix | 222.04 / 23.3 | 75.03 / 39.8 | 45.07 / 31.9 | 33.92 / 32.0 | 30.88 / 36.0 | 30.99 / 39.1 |
| 17 | mixed | 99.27 / 27.2 | 46.08 / 27.8 | 25.69 / 35.9 | 17.33 / 32.0 | 14.75 / 35.8 | 15.32 / 36.1 |
| 17 | real | 76.37 / 27.2 | 40.87 / 35.9 | 21.62 / 35.9 | 14.69 / 34.0 | 10.60 / 35.9 | 12.66 / 38.3 |
| 18 | matrix | 442.92 / 43.2 | 133.52 / 43.8 | 83.12 / 51.9 | 66.43 / 56.0 | 71.42 / 66.6 | 61.88 / 68.9 |
| 18 | mixed | 200.38 / 43.1 | 86.39 / 45.7 | 47.33 / 51.8 | 33.54 / 63.8 | 56.57 / 67.0 | 34.87 / 67.3 |
| 18 | real | 153.29 / 39.3 | 67.41 / 43.7 | 37.69 / 51.8 | 27.75 / 60.0 | 24.49 / 67.5 | 25.59 / 67.4 |

At 16 wires, eight independent single-worker pools completed the mixed batch in 7.30 ms, 3.72× faster than evolving one circuit at a time using the eight-worker pool. Total CPU time fell from 190.39 to 53.20 ms, close to the 50.65 ms of serial execution. Peak RSS was similar (19.7 → 19.8 MiB). The shared pool came close at 8.02 ms. At 17 wires, eight independent single-worker pools gave the shortest medians in all three families. At 18 wires the fastest policy depended on the gates. The real batch favored eight single-worker pools, mixed favored four pools of two, and matrix favored the shared pool. Shared required more memory than the four pools of two for all three families at 18 wires. The small differences near parity are sensitive to timing variation. These fixtures all have equal depth and width within a batch. They leave the choice for uneven workloads open.

## Limiting the number of active states

The [load control](batch-workers-load.csv) sweeps one, two, four and eight concurrent states with a single worker per state. Four pools of two workers are included as a reference. The CPU column in the raw data measures aggregate CPU time including synchronization. The units and repetition counts below are the same as in the preceding table.

| Wires | Family | Serial | 2×1 | 4×1 | 8×1 | 4×2 |
|---:|---|---:|---:|---:|---:|---:|
| 17 | matrix | 221.99 / 27.2 | 113.29 / 27.3 | 58.91 / 29.6 | 30.90 / 38.8 | 33.89 / 32.0 |
| 17 | mixed | 99.80 / 27.2 | 51.31 / 23.4 | 27.59 / 31.5 | 14.77 / 36.0 | 17.41 / 34.0 |
| 17 | real | 76.47 / 31.3 | 39.28 / 27.3 | 20.39 / 31.6 | 10.49 / 36.0 | 14.71 / 38.0 |
| 18 | matrix | 442.85 / 43.2 | 227.44 / 47.4 | 115.54 / 55.6 | 70.44 / 66.5 | 66.77 / 56.1 |
| 18 | mixed | 200.34 / 43.2 | 105.24 / 47.4 | 83.30 / 55.5 | 57.87 / 67.9 | 33.70 / 59.1 |
| 18 | real | 153.57 / 43.2 | 78.14 / 47.4 | 40.22 / 55.7 | 24.33 / 66.0 | 27.95 / 59.5 |

For 17-wire mixed, increasing concurrent states from two to eight kept CPU time near the serial total (100.44 → 105.68 ms) and reduced wall time. For 18-wire mixed, CPU time more than doubled (207.40 → 426.82 ms). Four single-worker pools still took longer than eight. Four pools of two finished in 33.70 ms using 245.75 ms of CPU time. The corresponding real circuits continued to benefit from eight independent single-worker pools. A complex buffer at 18 wires uses 4 MiB, so eight simultaneously active buffers need 32 MiB before accounting for other data, whereas a real buffer uses half as much. Cache capacity or shared memory bandwidth may contribute to the difference. This experiment measures process time and RSS and cannot identify the hardware cause. Worker placement and changes in the gate kernel also affect the comparison. There is insufficient evidence to set a universal dispatch threshold by width.

## Verification and replay

Each policy reproduced the serial digest for every family and width. Each digest covers all complex amplitudes (binary64 real and imaginary parts, in address order) followed by 256 ordered shots per seed for seeds 42, 159 and 1027, for each of eight states in order. The main suite verifies 96 circuits per configuration, 11,796,480 complex amplitudes and 73,728 shots. The load control verifies a subset in a fresh build. This checks agreement with the existing grouped solver across schedules. The H₂ trial sequence is iterative within each geometry. Its nine distances are independent, which is the unit of parallelism used by the [chemistry runner](../chemistry-readout/workspace-loads.md). The batch results here apply when all the submitted circuits are already available.

Use Python 3.11+ and the same Rust release environment as the [earlier pool comparison](early-pool.md). Run from the repository root.

```sh
b=docs/benchmarks/dense-crossover
python3 "$b/compare_batch_workers.py" build /tmp/qs-batch
python3 "$b/compare_batch_workers.py" /tmp/qs-batch/worker
python3 "$b/compare_batch_workers.py" /tmp/qs-batch/worker --single
```
