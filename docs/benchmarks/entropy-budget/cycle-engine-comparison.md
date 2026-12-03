# External simulators on the shared-control entropy benchmark

The crossover depends on representation and wire order. On the natural 26-wire circuit, DDSIM completed the workload in 1.07 ms, Aer in 29.6 ms and Quantsim in 2.30 s. The Quantsim baseline in this table (commit `064f711`) materialized the grouped statevector at this width. On the natural 500-wire circuit its conditional readout took 2.07 ms and retained only a small phase graph; Aer MPS took 532 ms. [Selector](../solver-selection.md)

| Natural wire order | Source bits | Quantsim auto | Aer MPS | MQT DDSIM | Qulacs dense |
|---:|---:|---:|---:|---:|---:|
| 16 | 31 | 2.21 ms | 18.4 ms | 0.85 ms | 39.9 ms |
| 24 | 47 | 550 ms | 27.9 ms | 1.04 ms | 910 ms |
| 26 | 51 | 2.30 s | 29.6 ms | 1.07 ms | 3.77 s |
| 28 | 55 | Heap guard | 31.4 ms | 1.11 ms | RSS guard |
| 56 | 111 | 0.305 ms | 62.9 ms | 6.89 ms | — |
| 100 | 199 | 0.482 ms | 103 ms | 4.94 s | — |
| 500 | 999 | 2.07 ms | 532 ms | 45 s timeout | — |
| 2,000 | 3,999 | 7.90 ms | 2.41 s | — | — |
| 8,192 | 16,383 | 31.7 ms | 14.4 s | — | — |
| 16,384 | 32,767 | 64.0 ms | 40.9 s | — | — |
| 32,768 | 65,535 | 128 ms | 130.36 s (extended trial) | — | — |

The table uses mask 0. At 16, 24, 26, 56, 100 and 500 wires, completed cells are medians of three processes. Other widths have one trial, and a dash means no trial. At 26 natural wires the median peak RSS was 2,151 MB for Quantsim, 80 MB for Aer, 83 MB for DDSIM and 1,641 MB for Qulacs. At 500 natural wires Quantsim and Aer used 3.05 and 88.3 MB respectively. At 2,000 wires all 32 deliberately supported probes still had representable amplitudes in both engines. From the 4,096-wire trials onward all 64 expected amplitudes rounded to zero in the binary64 interchange format. The [scaled readout replay](scaled-amplitudes.md) verifies the phase and magnitude of the occupied probes beyond that range.

At 24 shuffled wires the timings were 550 ms for Quantsim, 36.8 ms for Aer, 158 ms for DDSIM and 911 ms for Qulacs. At 56 shuffled wires Quantsim and Aer completed in 0.281 and 94.4 ms. Across three different source masks at 24 wires, DDSIM consistently had the shortest natural-order time and Aer the shortest shuffled-order time.

**Longer limits distinguish memory from elapsed time.** At 56 shuffled wires DDSIM timed out after 120 s at 4.38 GB RSS. At 100 shuffled wires Aer reached the 5 GB RSS guard in 76 s. At 32,768 natural wires Aer completed in the extended trial at 596 MB RSS and Quantsim used 21.3 MB. This width is a lower bound on Aer's natural-order capacity. The preceding Quantsim-only capacity sweep reached 8.35 million wires in both orders on three masks. [Extended trials](cycle-engine-extended.csv) · [Capacity sweep](shared-cycle-capacity.md)

**Quantsim selector boundary.** On both layouts, automatic execution hit the guard at 28 and 52 wires. At 54 wires the conditional solver completed in 0.281 ms natural and 0.263 ms shuffled. The [compact readout follow-up](narrow-cycle-readout.md) measures the revised selector against these baseline results. [Admission rule](../../../crates/quantsim_core/src/core/grouped/phase_prefix.rs)

![Runtime and process RSS versus source bits, comparing natural and shuffled wire layouts](cycle-engine-comparison.png)

## Workload and measurement

Every engine receives the same signed path, two closing edges, terminal Hadamards, physical labels and 64 basis addresses. Each run returns complex amplitudes and 256 full-register samples using native seed 42. The Rust fixture exporter uses the archived capacity masks, seed 4517 for wire shuffling and seed 1841 for probe generation. The two fixed quarter turns add no random source bits. The ensemble at width n contains 2n−1 independently chosen input and edge signs. [Capacity experiment](shared-cycle-capacity.md) · [Fixture exporter](src/bin/tree_capacity.rs)

The timers cover native circuit construction, evolution, amplitude extraction and native sampling. Fixture interchange, imports and independent checks are outside the simulator timer. Each row comes from a fresh process on an Apple M1 Max with 32 GB RAM, with one simulator worker and single-threaded BLAS. Whole-process time and OS peak RSS include the host runtime and bindings. External processes use a sampled decimal 5 GB RSS guard; a rejected trial can briefly exceed that value. Quantsim also enforces its existing live-heap and projected-allocation guards. The primary sweep used a 45 s whole-process limit and stopped increasing width for an engine/layout after its first resource stop. Quantsim was retested after its representation changes at 54 wires. [All trials](cycle-engine-trials.csv)

| Engine | Representation and readout |
|---|---|
| Quantsim 0.4.5, commit `064f711` | Public automatic path. The small shared-cycle fixtures take ordinary grouped evolution. The exact conditional phase representation is eligible above 53 active wires. The large runs use the existing capacity worker. |
| Qiskit Aer 0.18.4, Qiskit 2.6.2 | Double-precision MPS, LAPACK, zero configured truncation threshold and no bond cap. Through 64 wires the adapter uses native amplitude lookup. Above 64, it saves the MPS and contracts the 64 requested bit strings in NumPy. This extraction is timed; Aer supplies all samples. [Adapter](cycle_engines/aer_mps.py) · [Aer options](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.AerSimulator.html) |
| MQT DDSIM 2.7.0, MQT Core 3.11.0 | Native decision diagram with approximation fidelity 1. The same diagram supplies seeded sampling and amplitude lookup by arbitrary-width bit string. [Adapter](cycle_engines/mqt_dd.py) · [DDSIM](https://mqt.readthedocs.io/projects/ddsim/en/latest/) |
| Qulacs 0.6.14 | Native complex128 statevector with indexed amplitude lookup and seeded sampling. [Adapter](cycle_engines/qulacs_dense.py) |

The controlled S and S† gates place this circuit outside Stim's Clifford gate set. [Stim's supported workload](https://github.com/quantumlib/Stim)

## Correctness

All 151 completed trials passed their amplitude and shot checks. The worst relative error on a representable occupied amplitude was 4.79 × 10⁻¹² (rounded upward), and all 38,656 sampled words satisfied the exact support constraints.

External checks compare all 64 complex probes without phase alignment. Both the maximum error scaled by the largest reference amplitude and the maximum relative error on individual representable occupied probes must be at most 10⁻⁷. The 32 deliberately supported probes can underflow at large widths; when all references round to zero the worker checks the returned zeros and leaves relative errors blank. Every sampled word must satisfy every deterministic target constraint. The CSV also records the largest per-wire fair-coin deviation in standard errors, including target draws conditioned on exterior bits. These finite samples check support and marginals; the engines consume their own random streams, so their ordered bit strings can differ. The native wide Quantsim worker additionally replays every random draw. [Independent checks](cycle_engines/worker.py)

## Replay

The [mask archive](cycle-engine-masks.zip) contains the exact prefixes needed for these trials, copied from the capacity sweep. The driver expects the three Python 3.11 environments under `target/qedc-env`, `target/mqt-ising` and `target/qulacs-venv` with the versions in the method table. The CSV includes a SHA-256 digest for each complete fixture. To reproduce the primary sweep on macOS, use a fresh output path and issue the widths in the order shown.

```sh
bench=docs/benchmarks/entropy-budget
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin tree_readout --bin tree_capacity
unzip -o "$bench/cycle-engine-masks.zip" -d target/cycle-engine-replay-masks
compare() { python3 "$bench/compare-cycle-engines.py" --mask-dir target/cycle-engine-replay-masks "$@"; }
out=target/cycle-engine-replay.csv
compare 16 24 28 30 56 100 500 1000 2000 4096 8192 --output "$out"
compare 16 24 26 56 100 500 --repeats 3 --output "$out"
compare 16384 32768 --layouts natural --engines quantsim aer_mps --output "$out"
compare 40 --layouts shuffled --engines aer_mps mqt_dd --output "$out"
compare 24 --mask 1 --output "$out"
compare 24 --mask 2 --output "$out"
compare 52 54 --engines quantsim --probe-after-stop --output "$out"
extended=target/cycle-engine-extended-replay.csv
compare 56 --layouts shuffled --engines mqt_dd --timeout 120 --output "$extended"
compare 100 --layouts shuffled --engines aer_mps --timeout 120 --output "$extended"
compare 32768 --layouts natural --engines aer_mps --timeout 180 --output "$extended"
```
