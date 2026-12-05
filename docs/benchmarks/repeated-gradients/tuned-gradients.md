# Single-plan gradient selection and native worker scaling

December 4, 2026. All runs use one public reverse plan for the complete weighted energy and all independent Ry derivatives, except the explicitly labeled four-plan control. Baseline is commit `088a65e`. The [previous sweep](wide-gradients.md) defines the seed-443 mixed chains, two-leg ladders, logical permutation, measured terms and parameter bindings. No production API changes are required.

## Selection

Each canonical MPS rotation group saves an MPS checkpoint and later computes derivatives by sweeping all paired sites. The selector now includes those site visits in the cost comparison. The estimate in local amplitude-operation visits is `1024 × authored gates + 256 × rotation groups × paired sites` for the canonical competitor. The weights are empirical. The bounded deferred-CZ competitor keeps the gate-only budget, and the sparse active-wire competitor keeps its own work estimate. Light cones still have independent limits on width (10 wires), total stored operations, graph visits and total estimated work.

The 512-qubit four-round fixture has 5,118 gates and 1,036 rotation groups on 256 sites. Its 768 cones need an estimated 16,011,776 visits. The former gate-only budget was 5,240,832. The revised canonical estimate is 73,136,128 visits. A two-wire unitary that exactly exchanges two computational basis states also uses swaps in the forward and reverse cone traversal. This applies to either CX direction and SWAP. A nonzero phase or additional matrix entry goes through the existing matrix path.

Native evaluation uses the current Rayon pool for independent observable windows (a caller can install a pool or set `RAYON_NUM_THREADS` before startup), and merges each energy and derivative contribution in the original serial order. Plans below 32,768 estimated visits or with one window evaluate sequentially. WebAssembly uses the serial kernel.

## Measurement

Each timing is the median of three fresh Apple M1 Max processes, with the largest whole-process peak RSS across those trials. Worker counts set the Rayon pool size, with the other thread controls set to one. Reused timings exclude plan construction, warm up once and measure two changed parameter vectors. The cold target timings include plan construction, discovery and one complete evaluation. Input parsing and output formatting are outside both timers.

## The 512-qubit target

All 768 terms and 2,048 independent derivatives are included in each evaluation. Peak RSS covers the complete process. Workers are native threads on the same host.

| Version and execution | Plans | Workers | Reused ms | First call ms | Reused peak MiB |
|---|---:|---:|---:|---:|---:|
| Previous canonical MPS | 1 | 1 | 799.39 | 795.70 | 70.42 |
| Previous explicit observable cones | 4 | 1 | 51.00 | — | 10.38 |
| Tuned explicit observable cones | 4 | 1 | 36.46 | — | 10.91 |
| Tuned automatic observable cones | 1 | 1 | 36.28 | 38.19 | 6.89 |
| Tuned automatic observable cones | 1 | 2 | 18.89 | 20.91 | 7.20 |
| Tuned automatic observable cones | 1 | 4 | 10.15 | 12.54 | 7.48 |
| Tuned automatic observable cones | 1 | 8 | 5.57 | 7.63 | 7.86 |

The unsplit plan reaches 6.51× parallel speedup from one to eight workers. The four-plan control uses the same final cone kernel. A selector-only pilot with the original two-wire matrix math took 50.7 ms on one worker. The shorter final time includes direct basis-state swaps. The single-plan method saves memory because all terms share one circuit schedule and one parameter binding.

## Chain and ladder sweep

Times are milliseconds per energy and complete gradient after warm-up. RSS columns give MiB on one worker for both versions. The last timing column uses an eight-worker pool where measured. The single-pair circuit has one window and executes sequentially under every pool setting.

| Circuit | Qubits | Rounds | Terms | Current route | Previous 1 | Tuned 1 | Tuned 8 | Previous / tuned peak MiB (1 worker) |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| Chain | 2,048 | 2 | 3,072 | Cones | 5.976 | 4.467 | 1.133 | 10.05 / 10.33 |
| Chain | 512 | 4 | 768 | Cones | 799.389 | 36.279 | 5.573 | 70.42 / 6.89 |
| Chain | 128 | 3 | 192 | Cones | 1.132 | 0.827 | 0.255 | 3.19 / 3.39 |
| Chain | 128 | 4 | 192 | Cones | 56.604 | 9.176 | 1.539 | 9.72 / 3.84 |
| Chain | 128 | 4 | 1 | Cones | 0.058 | 0.040 | 0.040 | 2.98 / 3.02 |
| Chain | 128 | 6 | 192 | Canonical MPS | 450.688 | 441.556 | 445.496 | 25.58 / 25.86 |
| Chain | 128 | 8 | 192 | Canonical MPS | 4,353.033 | 4,349.240 | — | 71.62 / 72.38 |
| Ladder | 128 | 3 | 192 | Cones | 30.611 | 3.590 | 0.652 | 7.66 / 3.48 |
| Ladder | 128 | 4 | 192 | Cones | 64.899 | 5.762 | 1.017 | 12.30 / 3.78 |
| Ladder | 128 | 6 | 192 | Canonical MPS | 2,149.068 | 2,154.938 | — | 50.64 / 50.20 |
| Ladder | 10 | 6 | 15 | Canonical MPS | 2.342 | 2.411 | — | 3.19 / 3.19 |

All 22 sweep energies and all 22,136 derivatives were compared at both commits. 14 complete vectors matched the baseline bit for bit. For every unsplit case measured at multiple thread counts, every energy and gradient bit matched the tuned one-worker result. The six-round chain uses canonical MPS and took 442–449 ms at one through eight workers.

## Numerical checks

The independent 60-digit reference for the target evolves dense states on conservative observable supports. It checks both energies and all 4,096 derivatives across the two bindings. The previous canonical MPS produced maximum absolute errors of 6.88 × 10⁻¹³ for energy and 2.06 × 10⁻¹³ for a derivative. The corresponding errors for the tuned single plan were 8.19 × 10⁻¹⁵ and 1.61 × 10⁻¹⁵. The earlier small controls also exercise a full-register oracle. Both the new wide chain and ladder references and the earlier mixed fixtures use the existing high-precision oracle. In total these checks cover 22 energies and 17,184 derivatives across 12 fixtures. [Errors by fixture and binding](tuned-cone-reference.csv)

## Replay

```sh
python3 docs/benchmarks/repeated-gradients/tuned_gradient_sweep.py /tmp/qs-tuned-gradients --reference
```

[Machine-readable timings](tuned-gradient-summary.csv) · [Individual trials](tuned-gradient-trials.csv) · [Full-vector comparisons](tuned-gradient-checks.csv) · [Independent reference results](tuned-cone-reference.csv) · [60-digit reference check](tuned_cone_reference.py)
