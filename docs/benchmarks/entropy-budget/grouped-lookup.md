# Grouped wire lookup across circuit shapes

A physical-wire index and stable logical factor order remove repeated searches during preparation. At 20,000 wires, grouped preparation fell from 376 ms to 1.37 ms even with one-wire gates alone. The same implementation handled 10,000 joins followed by inverse gates and splits in 4.99 ms. All five workloads retained their original readout bits and seeded shot order.

| Direct grouped workload at 20,000 wires | Largest final group | Prepare before / after, ms | Prepare + 256 lookups + 256 shots before / after, ms | Peak RSS before / after, MB |
|---|---:|---:|---:|---:|
| Local H and signed Z | 1 | 376.49 / 1.37 | 474.81 / 100.03 | 11.58 / 11.80 |
| 12-edge star | 13 | 387.55 / 2.95 | 488.86 / 104.38 | 11.86 / 12.08 |
| 12-edge chain | 13 | 387.61 / 2.28 | 488.91 / 104.95 | 11.88 / 12.08 |
| 10,000 disjoint pairs | 2 | 716.70 / 3.25 | 783.03 / 69.76 | 14.48 / 14.71 |
| 10,000 disjoint pairs, each joined then split | 1 | 1,910.42 / 4.99 | 2,014.62 / 106.29 | 15.84 / 16.09 |

With H and signed Z alone, the old 5,000-, 10,000- and 20,000-wire preparations took 24.75, 99.68 and 376.49 ms. Indexed preparation took 0.37, 0.78 and 1.37 ms. The 20-wire star took 0.129 ms before and 0.128 ms after. Compact phase execution and the existing 16-edge star switch were also exercised through the automatic entry point. [All 120 matched cases](grouped-lookup-trials.csv)

## Rechecking the two-H star crossover

The following comparison uses the new wire index on both sides. Both executables used automatic selection. One experimental copy permitted compact phase factors below the production threshold. The experiment checked the actual representation by its stored amplitude slots.

| Total wires | Edges | Grouped / compact preparation, ms | Grouped / compact mixed total, ms | Grouped / compact peak RSS, MB | Compact total faster, paired seeds |
|---:|---:|---:|---:|---:|---:|
| 20 | 10 | 0.037 / 0.007 | 0.107 / 0.116 | 2.74 / 2.80 | 0/3 |
| 20 | 11 | 0.070 / 0.007 | 0.140 / 0.110 | 2.83 / 2.80 | 3/3 |
| 100 | 11 | 0.081 / 0.017 | 0.544 / 0.516 | 2.88 / 2.87 | 2/3 |
| 100 | 12 | 0.139 / 0.016 | 0.604 / 0.511 | 3.00 / 2.87 | 3/3 |
| 20,000 | 4 | 3.844 / 2.960 | 102.129 / 101.239 | 11.81 / 13.43 | 3/3 |
| 20,000 | 12 | 3.479 / 2.772 | 103.098 / 102.294 | 12.12 / 13.48 | 1/3 |
| 20,000 | 15 | 4.685 / 2.704 | 103.487 / 101.162 | 14.06 / 13.43 | 3/3 |

At 20,000 wires, approximately 0.10 seconds of lookup and sampling work is common to both routes. Three seeds have limited resolving power for small differences in these mixed totals. RSS includes register-wide storage on both routes and becomes favorable to the compact route later than preparation time. Per-case comparisons preserved all 18,432 ordered full-register shots across routes. At 20 and 100 wires the phase-sensitive probes agreed within 10⁻¹⁰ in units of the pre-H amplitude. At 20,000 wires the global star amplitudes are below the representable range. [All 72 crossover cases](grouped-lookup-crossover.csv)

## Measurement and replay

Measured December 2, 2026 on an Apple M1 Max, native release build, one Rayon worker, standard allocator. Every circuit starts with H on all wires and independently seeded Z signs. Pair phases are signed quarter turns. Entangling workloads finish with an H on wires zero and one. Star and chain use the first 13 active wires in the cross-shape comparison. The pairs workloads cover the entire register. Mask seeds were 21, 53 and 89. Every case ran sequentially in a fresh process in randomized paired order. Timings are medians over seeds. Each preparation at up to 100 wires and fewer than 15 edges is itself the median of 21 fresh preparations. Readout and wider preparations are single measurements per seed. RSS is the macOS process high-water mark including the verification stage, in decimal MB.

The before/after sweep compared exact bytes for 30,720 amplitude lookups and 30,720 ordered full-register shots, plus selected marginals and group membership, minimum supported address and stride, and reference phase. Wide circuits with flat preparation can underflow in public global-amplitude readout. The local-only 5,000-wire control returned the same smallest signed subnormal on both builds. For these widths the amplitude comparisons establish compatibility; marginals and shots provide meaningful observable checks.

Replay from the repository root, supplying a checkout or copy of the pre-index core for the first command. The measured baseline snapshot in this workspace is `target/group-lookup-baseline`.

```sh
cd docs/benchmarks/entropy-budget
python3 run-grouped-lookup.py build ../../../target/group-lookup-baseline ../../../target/grouped-lookup/before
python3 run-grouped-lookup.py build ../../../crates/quantsim_core ../../../target/grouped-lookup/after
python3 run-grouped-lookup.py run ../../../target/grouped-lookup/before ../../../target/grouped-lookup/after grouped-lookup-trials.csv
python3 run-grouped-lookup.py build ../../../crates/quantsim_core ../../../target/grouped-lookup/phase --allow-small-phase
python3 run-grouped-lookup.py crossover ../../../target/grouped-lookup/after ../../../target/grouped-lookup/phase grouped-lookup-crossover.csv
```
