# A compact phase factor for connected signed graphs

December 2, 2026 · Apple M1 Max · native release · one worker · 250 MB decimal process allocation guard. Five saved masks and seeds (53, 103, 197, 311, 509) from the [wire-order experiment](README.md) prepare 100 uniform signed wires. Each edge applies a controlled phase of +i or −i. The optional last gate is H on physical wire zero.

The baseline used the production grouped signed-star implementation from the preceding experiment. The candidate replaces its hub-only recognizer with a connected-graph phase factor. Both workers ran the same public compact planning and execution calls and the same benchmark code. Each input had four fresh-process timings per version, two in each order. Timing starts after constructing the circuit and ends when the state is ready. RSS covers the entire timing worker. Readout checks used separate processes.

| 100-wire input | Completed seeds, old / new | Plan only, old / new (µs) | Plan + evolution, old / new (µs) | Peak RSS, old / new (MB) |
|---|---:|---:|---:|---:|
| Star, 99 edges | 5 / 5 | 7.56 / 5.19 | 33.19 / 45.56 | 2.51 / 2.54 |
| Star, final H | 0 / 5 | — / 6.23 | — / 48.54 | — / 2.54 |
| Chain, 99 edges | 5 / 5 | 17.23 / 15.23 | 103.77 / 103.44 | 2.61 / 2.61 |
| Chain, final H | 5 / 5 | 17.67 / 15.21 | 107.85 / 102.48 | 2.61 / 2.61 |
| Random tree + 50 chords, 149 edges | 0 / 5 | — / 7.71 | — / 55.73 | — / 2.62 |
| Random tree + 50 chords, final H | 0 / 5 | — / 7.92 | — / 57.40 | — / 2.64 |

Medians aggregate twenty timed processes per cell. All three incomplete baseline cases reached the worker's 250 MB RSS allocation guard. An independent, previously measured QDD had a different guard of 16,384 reachable nodes. Its forest selector stopped on all five chorded inputs at interactions 40–54, before the extra edges or H. Production kept its MPS route on both chains. On the uncomplicated star the general representation added 12.37 µs over its specialized predecessor.

The dense editor and compact grouped path share the same quadratic phase coefficients. The dense editor compiles them to parity lookup tables, including through CX permutations. The wide path evaluates them at the requested address. It admits a connected component of at least 17 flat signed wires after local preparation, with signed CZPow edges and optional spectator wires. For a terminal H on a component wire it uses conditional readout starting at 28 active wires. Below that it preserves the existing handoff and seeded sequence. An intermediate edge cancellation that can separate a singleton, or a later sequence of mixing gates, uses the existing fallback. Wide conditional readout has its own reproducible sampling order.

The general implementation also completed the [774-case 5 GB sweep](../entropy-budget/production-star-optimized.md). Every case retained its prior public solver route, gate count and maximum error across eight amplitude probes.

**Correctness.** Across 12, 18 and 100 wires, all 141,900 amplitude checks passed. For 12 wires the check covered every address. For larger widths it used 256 seeded random addresses, each single-bit address, zero and all ones. The reference computes the phase directly from the saved signed edges. At a final H it explicitly sums or subtracts the two input amplitudes. Maximum error in units of 2⁻ⁿᐟ² was 1.34 × 10⁻¹² overall and 4.25 × 10⁻¹⁴ at 100 wires.

All 69,120 candidate shots reproduced when the same seeds were replayed. At 12 and 18 wires, 30,720 grouped shots matched the explicit grouped executor shot for shot. At 100 wires, another 15,360 grouped shots matched an independent reconstruction of the draws. For final H, that reconstruction computes the conditional target probability directly from the analytic output amplitudes after drawing the other bits. The remaining 23,040 shots came from MPS chain cases and retained their previous seeded digests. All 75 cases that completed on both binaries produced matching before/after digests. Wide final-H cases that previously stopped have no baseline stream in this experiment.

[Raw paired timings and verification](phase-graph-trials.csv) · [Reference and checks](src/phase_graph.rs)

To replay with the current worker on macOS:

```sh
cargo build --release --locked --manifest-path docs/benchmarks/qdd-order/Cargo.toml --target-dir target
python3 docs/benchmarks/qdd-order/run-phase-graph.py --output /tmp/phase-graph.csv
```

For paired timing, compile the same worker and verification code against the previous signed-star core and supply its binary with `--before`.
