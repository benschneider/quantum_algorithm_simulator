# Growing a group without keeping two state vectors live

The [direct product comparison](direct-rows.md) measures writing joined amplitudes directly into reserved storage. Apply its baseline patch first to replay the preceding results.

December 5, 2026. On an Apple M1 Max, a 24-wire chain ended with 256 MiB of amplitudes. Its four-worker peak fell from 515 to 263 MiB and evolution took 46 ms, down from 52 ms. The same change saved memory when joining pairs, with a runtime penalty at four and eight workers.

## When to grow

The native grouped solver first looks for sufficient existing capacity. For a join without an explicit budget, it can now ask the allocator to enlarge an input if the output occupies at least 8 MiB, the input supplies at least a quarter of that length and the join is wider than any group already split in this evolution. A failed reservation falls through to the existing allocation path. The split history is a single width per state. It may suppress growth in an unrelated group after a large split. Independent groups can grow to equal widths when neither has split. Explicit budgets retain their admission rules. WebAssembly keeps its previous implementation.

The [tensor update](../../../crates/quantsim_core/src/core/grouped/rejoin.rs) preserves the original wire and multiplication order. When the low input supplies the storage and the high input has two entries, each worker reads a low value once and writes the corresponding elements of both output halves. All reads precede overwriting their own input. No other worker needs that input.

A [pilot](group-growth-pilot.csv) with no split history raised peak RSS from about 99 to 355 MiB on a repeated 22-wire split and join. [Compacting and shrinking](group-growth-trim.csv) still reached about 195 MiB. Retaining spare capacity reduced the peak but could leave excess storage in the returned state. The width guard recovered the original 99 MiB without changing the split storage policy. Pilot timings are exploratory. The verified comparison below uses the final guard.

## Evolution and peak RSS

Each cell gives before / after. The [worker](group_growth.rs) constructs the circuit before the timer, runs the public grouped solver once in a fresh process, then records the process high-water mark before exporting amplitudes or sampling. Four timing rounds alternate build, circuit and worker order. Times are medians, memory is the largest observed peak. A separate verification round is excluded. [All 36 fixtures and individual observations](group-growth.csv)

| Width per group | Circuit | 1 worker (ms) | 4 workers (ms) | 8 workers (ms) | 4 workers (MiB) |
|---:|---|---:|---:|---:|---:|
| 18 | chain | 1.33 / 1.38 | 1.24 / 1.14 | 1.49 / 1.47 | 10.7 / 10.7 |
| 18 | pairs | 1.10 / 1.09 | 0.82 / 0.84 | 1.05 / 1.03 | 8.0 / 8.1 |
| 18 | split | 5.31 / 5.28 | 3.54 / 3.62 | 3.75 / 3.66 | 8.7 / 10.8 |
| 18 | independent | 2.42 / 2.37 | 2.14 / 1.91 | 2.51 / 2.58 | 16.8 / 14.8 |
| 20 | chain | 5.16 / 4.40 | 3.39 / 3.02 | 3.99 / 3.32 | 34.8 / 22.8 |
| 20 | pairs | 3.99 / 3.77 | 2.61 / 2.71 | 2.80 / 2.91 | 24.2 / 20.2 |
| 20 | split | 22.53 / 22.59 | 13.93 / 13.53 | 12.04 / 11.87 | 26.9 / 26.9 |
| 20 | independent | 9.03 / 8.61 | 6.84 / 5.97 | 7.09 / 6.38 | 52.9 / 39.0 |
| 22 | chain | 19.60 / 16.60 | 12.66 / 11.71 | 13.59 / 9.88 | 130.8 / 70.8 |
| 22 | pairs | 17.52 / 15.54 | 9.39 / 10.27 | 9.23 / 8.84 | 88.4 / 68.2 |
| 22 | triple | 15.92 / 14.63 | 13.87 / 11.01 | 26.35 / 19.62 | 88.1 / 68.1 |
| 22 | balanced | 9.80 / 9.80 | 7.30 / 7.01 | 6.63 / 6.59 | 67.1 / 67.2 |
| 22 | offset | 16.46 / 16.53 | 11.09 / 11.04 | 15.80 / 15.21 | 74.8 / 74.8 |
| 22 | split | 90.94 / 91.41 | 52.76 / 50.84 | 44.75 / 42.74 | 99.0 / 99.1 |
| 22 | three | 113.93 / 113.45 | 60.41 / 59.74 | 53.30 / 52.87 | 115.1 / 115.1 |
| 22 | return | 83.11 / 81.44 | 41.43 / 42.43 | 35.06 / 32.68 | 130.9 / 102.9 |
| 22 | independent | 35.18 / 33.05 | 25.34 / 23.42 | 24.14 / 20.08 | 198.9 / 137.0 |
| 22 | real | 357.44 / 353.31 | 125.84 / 131.67 | 92.61 / 88.67 | 131.3 / 71.0 |
| 22 | mixed | 423.86 / 421.45 | 132.54 / 135.07 | 106.15 / 102.24 | 131.1 / 71.0 |
| 19 | chain | 2.54 / 2.33 | 1.98 / 1.71 | 2.29 / 2.14 | 18.8 / 14.8 |
| 24 | chain | 78.61 / 65.58 | 52.33 / 45.94 | 43.53 / 34.55 | 514.9 / 262.8 |
| 24 | pairs | 71.28 / 64.52 | 35.85 / 38.46 | 28.52 / 31.66 | 345.0 / 261.1 |

The chain adds one rotated wire per join, pairs add two, and triple uses a three-input Toffoli. Balanced merges equal groups. Offset tests a small donor. Split, three and return exercise repeated joins. Independent evolves two disconnected chains, each of the listed width. Real and mixed are seeded circuits (311). The 24-wire pair circuit took 7% longer at four workers and 11% longer at eight. At four workers the 22-wire real and mixed cases took 5% and 2% longer. Small differences require more repetitions. The memory reduction was the most consistent gain.

## Allocator dependence and correctness

An [allocation trace](group-growth-events.csv) records requests of at least 512 KiB. On the real 22-wire circuit the original 32 and 64 MiB buffers overlapped. Four consecutive resizes preserved the address on this host, bringing the peak live large allocations from 96 to 64 MiB. [Forcing each resize to move or fail](group-growth-allocator.csv) brought peak RSS back to 131 MiB from 71 MiB. All four allocator modes produced the same output hash per circuit on real, mixed and pairs. This tests refusal of the growth request with a fresh allocation still available. Recovery from total memory exhaustion is outside the test.

For each build and worker count the comparison hashed 105,644,032 complex lookups and 27,648 shots across 36 fixtures. Every hash and maximum group size matched across both builds and all worker counts. All addresses were exported except for independent, which uses three slices covering each chain with the other at zero and the diagonal across both. Each fixture uses 256 shots for each of seeds 42, 159 and 1027. [Budget controls](group-growth-bounded.csv) checked 28 cases at one and four workers, with 19,972,096 amplitudes and 7,168 shots per configuration. The exact allowance admitted the circuit and one byte less failed at the original gate. The core passed 420 release tests and compiled for WebAssembly. Clippy completed with 18 warnings. The [H₂ sweep](../chemistry-readout/workspace-current.md) uses 10 and 12 wires, below the growth threshold.

## Replay

Copy the current source and benchmark files to a separate directory without build outputs. In that copy apply the [baseline patch](group-growth-baseline.patch) using git apply and run the build command below with /tmp/growth-before. Build the unchanged current source in the original checkout with /tmp/growth-after. Each source tree needs its own Cargo target directory. Use Python 3.11 or later. The [initial probe](group-growth-probe.patch) applies on top of the baseline. The [budget replay](rejoin-capacity.md) uses the same two source trees.

```sh
b=docs/benchmarks/dense-crossover
python3 "$b/compare_group_growth.py" build /tmp/growth-after
python3 "$b/compare_group_growth.py" /tmp/growth-before/worker /tmp/growth-after/worker
python3 "$b/check_growth_allocator.py" /tmp/growth-before/trace/worker /tmp/growth-after/trace/worker /tmp/events.csv
```
