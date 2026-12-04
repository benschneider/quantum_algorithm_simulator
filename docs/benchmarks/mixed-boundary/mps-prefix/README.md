# Sharing prefixes for paired-site MPS amplitude batches

The general MPS batch readout contracts a site's selected physical slice once for all requests that arrived with the same prefix. When the next site differs, each subgroup continues with its own boundary row. The scalar and batched paths use the same left-to-right multiplication and summation order. Results are written at their original positions, including duplicates. The evaluator processes windows of at most 256 requests, limiting the number of branch rows and remapped indices held at once. Bell support and alternating-chain readouts retain their specialized lookup.

The public circuit batch uses this path automatically for the general paired-site solver. An already-prepared readout can call `amplitudes_wide(&addresses)` to reuse circuit evolution across batches. [Batch traversal](../../../../crates/quantsim_core/src/core/paired_site/batch.rs) · [Prepared and public readouts](../../../../crates/quantsim_core/src/core/compact/amplitude.rs)

The follow-up benchmark adds automatic suffix sharing for consecutive addresses. [Direction comparison](../mps-direction/README.md)

## Matched results

These are medians of six fresh single-worker release processes per cell on an M1 Max. Prepared lookup excludes evolution. Public end-to-end time includes solver selection, evolution, the entire amplitude batch, and copying its values into the probe's output buffer. Peak RSS is the public worker's process high-water mark. Parsing, file output, and shot verification are outside the timers. Whole-process RSS includes the executable, input fixture and allocator. Each cell pairs the frozen scalar build with the updated build.

| Qubits | Max bond | Queries | Layout | Prepared lookup, scalar / shared (ms) | Public end to end, scalar / shared (ms) | Peak RSS, scalar / shared (MiB) |
|---:|---:|---:|---|---:|---:|---:|
| 64 | 16 | 256 | site-prefix | 3.949 / 0.079 | 8.066 / 4.138 | 3.80 / 3.95 |
| 64 | 16 | 256 | contiguous | 3.977 / 3.842 | 8.159 / 8.130 | 3.84 / 3.91 |
| 64 | 16 | 256 | scattered | 3.985 / 3.829 | 8.179 / 7.959 | 3.82 / 3.94 |
| 64 | 16 | 256 | eight-clusters | 3.986 / 0.179 | 8.144 / 4.371 | 3.84 / 3.96 |
| 256 | 16 | 256 | site-prefix | 17.528 / 0.193 | 35.698 / 18.494 | 6.79 / 6.86 |
| 256 | 16 | 256 | contiguous | 17.204 / 16.923 | 35.638 / 35.029 | 6.75 / 6.81 |
| 256 | 16 | 256 | scattered | 17.360 / 17.391 | 35.580 / 35.413 | 6.80 / 6.88 |
| 65 | 2 | 256 | site-prefix | 0.144 / 0.045 | 0.266 / 0.162 | 2.74 / 2.84 |
| 65 | 2 | 256 | contiguous | 0.150 / 0.133 | 0.272 / 0.255 | 2.73 / 2.80 |
| 65 | 2 | 256 | scattered | 0.149 / 0.142 | 0.271 / 0.272 | 2.72 / 2.80 |
| 64 | 16 | 2048 | site-prefix | 31.879 / 1.316 | 36.143 / 5.415 | 4.09 / 4.17 |
| 64 | 16 | 2048 | contiguous | 31.979 / 30.365 | 35.986 / 34.477 | 4.12 / 4.19 |
| 64 | 16 | 2048 | scattered | 32.382 / 31.197 | 36.711 / 35.140 | 4.07 / 4.20 |

The circuits use four Ry/Rz/CNOT brickwork rounds (one at 65 qubits) and a final Rz. The query generator shuffles the request order in every layout. In a site-prefix cluster the low-numbered wire pairs are fixed and the last sites vary. An integer-contiguous cluster varies the low address bits first. Eight clusters mixes requests from eight separate common prefixes. Scattered queries are uniform distinct addresses. On the 64-qubit, 256-query case, a single site-prefix cluster requires 368 site contractions, compared with 8,192 scalar contractions. The integer-contiguous batch still requires 7,508. Bond dimensions vary along the chain, so these counts do not translate directly to speedup. [Raw timings](trials.csv)

## Correctness

All 312 timed batches matched the scalar worker byte for byte. The 13 workloads cover 8,704 requested complex amplitudes. Separate checks after lookup sampled the full authored MPS at seeds 42, 159 and 1027, with 256 ordered full-register outcomes per seed. Both public and prepared workers reproduced the scalar streams for every workload. Layouts on the same authored circuit reuse the same shot reference. A regression test also covers an odd 129-qubit register, terminal X/SWAP/CNOT remapping, duplicates across lookup windows and rejection of out-of-range indices. [Amplitude and shot digests](checks.csv)

## Replay

Use the benchmark's Python environment. Save a public worker built from the scalar checkout, then build the updated worker with the `shared_mps` flag to enable prepared batch lookup in the probe. On the updated source, bypassing the general-MPS branch of `AmplitudeReadout::batch_values` in a disposable copy also exercises the scalar traversal. Public lookup always uses the linked library's production dispatch. Set `PYTHONPATH=docs/benchmarks/mixed-boundary` to use `run.build` with `HERE / "mps_prefix_lookup.rs"` as the source and an existing output directory. For the updated worker, also pass `rustc_args=("--cfg", "shared_mps")`.

```sh
python docs/benchmarks/mixed-boundary/mps_prefix_trials.py /path/to/scalar/worker /path/to/shared/worker /tmp/mps-prefix-trials
```
