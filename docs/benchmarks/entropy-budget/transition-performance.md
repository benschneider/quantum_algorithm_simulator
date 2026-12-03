# Where to switch on the two-H star

On the 100-qubit signed star with a final H on the hub and its first leaf, **12 edges (13 connected wires)** was the first tested size where compact execution reduced both total time and peak RSS on all twelve sign patterns. The current selector switches at 16 edges (17 connected wires). At 15 edges the compact route already took 0.454 ms against 1.556 ms for dense. These measurements cover the two-H star.

| Edges | Dense total, µs | Compact total, µs | Dense peak RSS, MB | Compact peak RSS, MB |
|---:|---:|---:|---:|---:|
| 8 | 471 | 469 | 2.55 | 2.61 |
| 9 | 476 | 468 | 2.54 | 2.63 |
| 10 | 490 | 467 | 2.59 | 2.64 |
| 11 | 519 | 462 | 2.69 | 2.62 |
| 12 | 584 | 459 | 2.83 | 2.65 |
| 14 | 972 | 453 | 3.67 | 2.66 |
| 15 | 1,556 | 454 | 4.90 | 2.69 |
| 16 | 2,656 | 452 | 7.00 | 2.69 |
| 17 | 4,858 | 448 | 11.16 | 2.70 |
| 20 | 36,153 | 441 | 69.97 | 2.70 |

Total includes automatic selection, state preparation, 256 random amplitude lookups and the first 256 seeded shots on that state. RSS includes the entire process through a second 256-shot batch. MB is decimal. Each total is a median of measured per-run sums.

![Dense and compact time and peak RSS across the switch](transition-performance.png)

## Where the time goes

| Operation, µs | 12 edges, dense | 12 edges, compact | 15 edges, dense | 15 edges, compact | 16 edges, dense | 16 edges, compact |
|---|---:|---:|---:|---:|---:|---:|
| Select and prepare | 153.5 | 20.3 | 1,019.7 | 21.3 | 1,997.0 | 21.9 |
| 256 amplitude lookups | 54.7 | 77.5 | 55.1 | 79.9 | 55.9 | 81.9 |
| First 256 shots | 375.4 | 362.0 | 481.0 | 350.7 | 601.9 | 347.9 |
| Next 256 shots, same state | 375.6 | 359.1 | 474.0 | 348.8 | 598.0 | 345.5 |

Dense lookups read a stored amplitude. Compact lookups reconstruct the contribution from the two mixed wires. Dense had the lower median lookup time at every tested size. For preparation plus lookups alone at 12 edges, the measured batch rates put the estimated break-even near 1,500 lookups on a single prepared state. This extrapolation assumes the same address mix and lookup rate.

At 9 edges compact won the mixed workload on all twelve masks, with a median advantage of 8 µs. At 11 edges compact also reduced median peak RSS, winning memory on ten of twelve masks. From 12 edges through 20 it won both metrics on every mask. The first run in each process gave the same ordering near the production switch. At 15 edges the first-run mixed workload took 1.782 ms dense and 0.493 ms compact.

## Measurement and replay

Measured December 2, 2026 on an Apple M1 Max in native release mode with one Rayon worker and the standard allocator. The sweep covers every size from 4 to 20 edges and the same twelve saved sign masks, with 408 fresh processes in randomized paired order. Each process prepared five fresh states. The first repetition is recorded separately. The tables use the median of the other four per mask, then the median across masks. Peak RSS is the operating system's high-water mark over the whole process.

Each pair used the same executable in a disposable copy of the core, with the shipping selector on one side and the opposite threshold decision on the other. The public readout verified which factor representation each run retained. Both routes received identical circuits, addresses and seed. The benchmark checked 52,224 complex amplitudes per route against the direct four-term sum. Maximum errors in units of the input amplitude were 4.25 × 10⁻¹¹ for dense and 2.10 × 10⁻¹⁵ for compact. Each route reproduced all 52,224 ordered shots from the independent sampler, including when the same state was sampled again.

Run from the repository root on macOS.

```sh
python3 docs/benchmarks/entropy-budget/run-transition.py
python3 docs/benchmarks/entropy-budget/report-transition.py
```

[Raw trials, including first and repeated readout](transition-trials.csv) · [Full 99-edge sweep](terminal-layer.md)
