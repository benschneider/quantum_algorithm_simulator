# 100-qubit entropy sweep at 5 GB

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
