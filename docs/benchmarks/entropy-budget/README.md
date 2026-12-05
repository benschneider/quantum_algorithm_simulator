# 100-qubit entropy sweep at 5 GB

The [500-qubit branching-tree sweep](tree-readout.md) compares natural and shuffled wire orders. Its [source-entropy check](tree-entropy.md) measures retained memory and readout time for 0, 500 and 999 random input bits. The [original capacity sweep](tree-capacity.md) and [compact authored circuit sweep](authored-storage.md) follow the same family to the 5 GB boundary.

The [shared-control cycle sweep](shared-cycle-capacity.md) measures how many signed inputs and edge phases fit when two cycles share an exterior wire. It uses the same 5 GB budget, amplitude queries and shot count as the tree sweep.

The [parity-rank experiment](parity-rank.md) compares exact terminal-H readout against automatic selection at fixed width and gate count, including a control with independent three-wire groups. The [mixed phase-gate sweep](parity-phase.md) extends it to Z and CZ and measures backend-compatible seeded sampling.

The [factored parity and CDF experiment](parity-cdf.md) measures cold and repeated reads, including full-support 60-wire CCZ triples. The [parity-coordinate follow-up](parity-basis.md) tests whether that independence survives CNOT mixing and measures the cost of preserving grouped shot order.

The [external-engine comparison](cycle-engine-comparison.md) replays the shared-control circuits on Quantsim, Qiskit Aer MPS, MQT DDSIM and Qulacs in both wire orders. The [narrow readout follow-up](narrow-cycle-readout.md) measures the change at 12–56 wires and checks historical seeded outcomes. The [four-engine rematch](cycle-engine-rematch.md) checks scaled amplitudes independently against Aer and measures the narrow rounding error across three input masks.

The [measured 5 GB capacity](phase-capacity.md) extends the four-phase graph in width and checks a fixed 100-qubit star through its first refused allocation.

The [grouped wire lookup comparison](grouped-lookup.md) covers local gates, stars, chains and disjoint pairs from 20 to 20,000 wires.

The [terminal Hadamard layer replay](terminal-layer.md) measures signed stars with two final H gates at every size from 1 to 99 edges. The [matched crossover benchmark](transition-performance.md) compares both representations around the switch. The [previous 5 GB sweep](phase-entropy-boundary.md) records the dense fallback and the 10,000-generator-bit phase graphs.

## Wire-index replay at 5 GB

On December 2, 2026, commit `4c78da1` completed all **2,229** cases on the same 100-qubit circuits and saved sign masks as the terminal-layer sweep. The largest individual peak rose from 4.70 to **4.80 MB**, on the 15-edge star with two final Hadamards, just before the 16-edge switch. All families reached their generator endpoints. The bit counts describe independently chosen circuit inputs and gate parameters.

| Circuit at endpoint | Generator bits | Evolution before / after, µs | Peak RSS before / after, MB |
|---|---:|---:|---:|
| Signed chain, 99 edges | 199 | 102.33 / 101.25 | 2.49 / 2.61 |
| Signed star, 99 edges | 199 | 43.79 / 42.02 | 2.44 / 2.51 |
| Signed star, 99 edges, two final H gates | 199 | 48.81 / 47.77 | 2.46 / 2.50 |
| CZ graph | 5,050 | 85.42 / 84.50 | 2.90 / 2.97 |
| Equivalent H–CX–H graph | 5,050 | 199.92 / 196.81 | 3.87 / 3.92 |
| Four-phase graph | 10,000 | 590.06 / 572.96 | 3.95 / 3.98 |
| Four-phase graph, final H | 10,000 | 592.38 / 596.33 | 3.96 / 3.98 |

Endpoint values are medians over 12 masks, one fresh process per circuit, using native release on an Apple M1 Max with one Rayon worker. Timings include automatic selection and evolution. Peak RSS includes amplitude readout. The two sweeps were run separately. For the two-H star at 15 edges, median evolution moved from 1.240 to 1.209 ms. At 16 edges, compact execution took 0.034 ms.

Every case reproduced its gate count, solver, and previous maximum probe error. Across 17,832 analytic amplitude comparisons, the largest deviation was 5.01 × 10⁻¹³ in units of the input amplitude. A separate ordered-shot check against the exact sampler passed all 4,608 draws at 22, 24, and 26 star edges. [Indexed replay trials](indexed-5gb-trials.csv) · [Previous matched trials](terminal-layer-trials.csv)

To reproduce, build the entropy worker using the command in the [terminal-layer report](terminal-layer.md#replay), then run from the repository root:

```sh
python3 docs/benchmarks/entropy-budget/run.py --budget 5000000000 --two-h-replay --output docs/benchmarks/entropy-budget/indexed-5gb-trials.csv
```

## Earlier sweeps

The signed-star factor completed all 774 cases in the [5 GB replay](production-star-optimized.md). It has since been generalized to connected phase graphs. The measurements below record the earlier dense-group baseline. [Comparison with the general phase factor](../qdd-order/phase-graph.md)

Measured December 2, 2026 on an Apple M1 Max in native release mode at simulator commit `f4c209f`. Both budgets used the same executable, one Rayon worker, twelve [saved masks](../cz-tableau-graphs.csv), and fresh sequential processes. MB and GB are decimal. The 5 GB replay completed all 640 original trials. A matched 250 MB replay completed 614 and guarded 26. All 614 shared completions selected the same solver, retained the same state bytes, and returned the same maximum error across eight phase-sensitive amplitude probes.

| 100-qubit circuit | Generator entropy (bits) | Fits at 5 GB | Median process peak | Median planning and evolution |
|---|---:|---:|---:|---:|
| Random graph, direct CZ | 5,050 | 12/12 | 2.92 MB | 0.084 ms |
| Same graphs, H–CX–H | 5,050 | 12/12 | 3.88 MB | 0.195 ms |
| Signed-phase chain, 99 edges | 199 | 12/12 | 2.51 MB | 0.107 ms |
| Signed-phase chain, 26 edges | 126 | 12/12 | 2.51 MB | 0.060 ms |
| Signed-phase star, 22 edges | 122 | 12/12 | 271.16 MB | 94.3 ms |
| Signed-phase star, 23 edges | 123 | 12/12 | 539.61 MB | 190 ms |
| Signed-phase star, 24 edges | 124 | 12/12 | 1.076 GB | 379 ms |
| Signed-phase star, 25 edges | 125 | 12/12 | 2.150 GB | 753 ms |
| Signed-phase star, 26 edges | 126 | 12/12 | 4.298 GB | 1,505 ms |
| Signed-phase star, 27 edges | 127 | 0/12 | Allocation guarded | — |

The boundary extension added 98 trials at 5 GB. Of these, 85 completed. All twelve 27-edge stars and their fixed-sign, zero-entropy control reached the requested-heap guard. Joining the 28th wire requires simultaneous 27- and 28-wire complex128 vectors (6.44 GB combined). The fixed-sign 26-edge star completed at 4.298 GB. The star state is a sum of two product states conditioned on its central wire. The observed exponential growth comes from storing the connected group as a dense vector.

## What was measured

The first 100 independent fair bits choose plus or minus on each wire. A random graph uses up to 4,950 more bits to switch CZ edges on or off in lexicographic order. The signed chain and star use one additional bit per edge to choose a controlled phase of +i or −i. For fixed-sign controls every bit is held at zero. Every computational-basis outcome has ideal amplitude magnitude 2⁻⁵⁰.

The worker measures planning and evolution through the public compact API. Whole-process peak RSS also includes the circuit, readout index when applicable, and eight amplitude probes. The largest relative complex-amplitude error over the 1,339 completed runs at both budgets was 3.56 × 10⁻¹⁴ or less. The parent records peak RSS even when a worker stops. Stopped trials have no completed peak or timing estimate in the summary.

The guard checks live requested heap before allocation and current RSS before growth of 1 MiB or more, reserving 1 MiB of headroom on the RSS check. The parent independently checks every completion against its requested budget. This is an allocation guard and can stop a run conservatively. The historical 250 MB pre-CZ result (505/640) used an older simulator. The matched 250 MB result above isolates the budget effect on the committed solver.

![Process memory versus generator entropy](memory-budget.png)

[Summary by family and entropy](summary.csv) · [Raw trials](trials.csv)

## Replay

From the repository root on macOS, with Python and Matplotlib available:

```sh
cargo build --release --locked --manifest-path docs/benchmarks/entropy-budget/Cargo.toml --target-dir target
python3 docs/benchmarks/entropy-budget/run.py
python3 docs/benchmarks/entropy-budget/report.py
```

## Matched 5 GB replay with the QDD

December 2, 2026, Apple M1 Max, release build, one worker, twelve saved masks. Across the 738 previously measured production cases, all statuses, solver choices, gate counts, retained state sizes and amplitude error measurements reproduced. All 640 original cases fit. In the 98 boundary cases, 85 fit and the 27-edge stars reached the allocation guard on all twelve masks and on the fixed-sign control.

We also ran the experimental QDD on all 376 signed star and chain cases in that replay, and added 36 larger signed stars for both production and QDD. QDD chose degree order for every star with an edge and authored order for every chain. Placing the hub first lets the diagram share the remaining product states conditioned on its value. This result uses the existing degree-order candidate; the extra partition-refinement candidate was never selected on these fixtures.

| Circuit (100 wires) | Generator bits | Production auto, ms / peak MB | Experimental QDD, ms / peak MB | QDD reachable nodes |
|---|---:|---:|---:|---:|
| Signed star, 12 edges | 112 | 0.134 / 2.65 | 1.80 / 3.58 | 112 |
| Signed star, 16 edges | 116 | 1.49 / 6.82 | 1.82 / 3.57 | 116 |
| Signed star, 18 edges | 118 | 5.78 / 19.43 | 1.91 / 3.59 | 118 |
| Signed star, 26 edges | 126 | 1,502 / 4,297.76 | 1.89 / 3.59 | 126 |
| Signed star, 27 edges | 127 | 0/12 fit | 1.94 / 3.59 | 127 |
| Signed star, 64 edges | 164 | 0/12 fit | 2.36 / 3.60 | 164 |
| Signed star, 99 edges | 199 | 0/12 fit | 2.94 / 3.60 | 199 |
| Signed chain, 99 edges | 199 | 0.107 / 2.51 | 2.97 / 3.62 | 199 |
| Random graph, direct CZ | 5,050 | 0.084 / 2.92 | — | — |

Each numeric cell gives the median of twelve fresh processes. Time covers solver selection, state preparation and evolution from already generated inputs (a public Circuit for production, an interaction list for QDD). Whole-process peak RSS also includes fixture storage and readout. Both workers used the same 5,000,000,000-byte allocation guard. The entropy QDD worker has no separate node limit. Graph families used the production tableau. The sparse custom gate kernel receives no work from these circuit families.

All 412 QDD runs completed. All 3,296 amplitude probes passed with maximum relative error 1.47 × 10⁻¹⁴. Across 725 completed production runs all 5,800 probes passed with maximum relative error 3.56 × 10⁻¹⁴. Each run used the same eight logical addresses and analytic complex phases. The entropy replay measures amplitudes only. The [ordering benchmark](../qdd-order/README.md) covers the QDD sampler and its same-seed difference from production.

Here 199 bits counts the 100 independent input signs and 99 independent interaction signs in the generator. It is the maximum for this 100-wire signed-star family. The 5,050-bit graph ensemble counts 100 signs and 4,950 optional edges.

![Measured memory for signed stars and chains at 5 GB](replay-5gb.png)

[Production replay](replay-5gb.csv) · [Production star extension](wide-stars-5gb.csv) · [QDD replay and extension](qdd-5gb.csv)

The commands below describe the pre-optimization replay on macOS. Use the entropy-budget executable built at commit `22cbb4d` for the historical production columns. The current worker and separate output files are documented in the [optimized replay](production-star-optimized.md).

```sh
cargo build --release --locked --manifest-path docs/benchmarks/qdd-order/Cargo.toml --target-dir target
# Use the pre-optimization entropy-budget binary in target/release for these baseline runs.
python3 docs/benchmarks/entropy-budget/run.py --budget 5000000000 --output docs/benchmarks/entropy-budget/replay-5gb.csv
python3 docs/benchmarks/entropy-budget/run-qdd.py
python3 docs/benchmarks/entropy-budget/run.py --budget 5000000000 --wide-stars --output docs/benchmarks/entropy-budget/wide-stars-5gb.csv
python3 docs/benchmarks/entropy-budget/compare-replay.py
```
