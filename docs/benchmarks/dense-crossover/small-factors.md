# Pair updates on small grouped factors

December 4, 2026. A joined factor stores complex amplitudes in a contiguous vector. H, Rx, Ry and Rz mix or scale entries that differ in the target bit. CX swaps each such pair when the control bit is set. The grouped solver already used these updates on native factors of at least 16 wires. Applying the same pair operations to smaller factors avoids gathering each local block of amplitudes and multiplying it by the full gate matrix. WebAssembly now runs the pair updates sequentially. The small-factor norm pass adds positive zero to recover the sign produced by the registry dot product, then sums squared magnitudes in address order. Small factors finish normalization at each gate and keep the existing separability checks. The larger native factors use the existing tiled updates. [Pair operations and matrix equivalence test](../../../crates/quantsim_core/src/core/grouped/dense.rs)

## Mixed circuits

One native worker, macOS arm64. Each fixture starts with Ry and CX gates on adjacent wires, followed by 150 seeded H, Rx, Ry, Rz, CX, CZ and SWAP gates on arbitrary wires. Table entries are median grouped evolution times for the complete circuits over seeds 53, 197 and 311 and six matched repetitions in alternating build order. Prefixes after the initial chain and after 21 more gates also exercise smaller factors. Each run wrote every complex amplitude and 256 seeded shots at each prefix. The combined outputs matched byte for byte across all 63 prefixes (933,300 amplitudes, 16,128 shots). Compilation, fixture construction, amplitude export and sampling are outside the evolution timer. [Fixture](small_factors.rs) · [Individual timings](small-factors-mixed.csv)

| Qubits | Before (ms) | Pair updates (ms) |
|---:|---:|---:|
| 2 | 0.022 | 0.019 |
| 4 | 0.029 | 0.024 |
| 8 | 0.162 | 0.100 |
| 10 | 0.568 | 0.323 |
| 12 | 2.137 | 1.170 |
| 15 | 17.173 | 9.511 |
| 16 | 15.404 | 15.235 |

## H₂ trial circuits

The mixed fixtures also ran through two release builds targeting `wasm32-unknown-unknown`. Node 22.16.0 executed both modules and compared the serialized amplitudes and seeded shots at all 63 prefixes byte for byte. The timings above are native.

Both builds reuse the Ry/CX layout. Times include worker startup and all nine geometries and average two paired runs in opposite orders. Peak memory is the largest process-tree RSS sample over the two runs, sampled every 10 ms. The native time column sums public amplitude calls across all workers. Every raw amplitude digest matched the previous sweep (371,712 amplitudes across 141 trials), and all 18 final energies reproduced the saved values exactly at each worker count. [Method and replay](../chemistry-readout/trial-sweep.md) · [Timing samples](small-factors-h2.csv)

| Orbitals | Workers | Sweep before / after (s) | Native calls before / after (s) | Peak before / after (MiB) |
|---:|---:|---:|---:|---:|
| 28 | 1 | 1.234 / 1.008 | 0.406 / 0.208 | 144 / 144 |
| 28 | 4 | 0.726 / 0.657 | 0.420 / 0.219 | 491 / 491 |
| 28 | 9 | 0.681 / 0.650 | 0.468 / 0.241 | 1060 / 1057 |
| 60 | 1 | 10.185 / 6.677 | 6.625 / 3.150 | 482 / 483 |
| 60 | 4 | 3.671 / 2.606 | 6.872 / 3.300 | 1855 / 1855 |
| 60 | 9 | 2.133 / 1.613 | 7.760 / 3.641 | 4130 / 4133 |

## Replay mixed controls

Run the following from the repository root for each build using distinct output directories. To reproduce the baseline restore `grouped.rs` and `grouped/dense.rs` from d845f84 in a separate checkout. Use the same fixture for each build. Compare the resulting binary files with `cmp` and set `RAYON_NUM_THREADS=1` for both. Each row on stdout gives width, seed, depth and seconds.

```sh
mkdir -p /tmp/factor-control
PYTHONPATH=docs/benchmarks/mixed-boundary python3 -c 'from run import build, Path; build(Path("/tmp/factor-control"), Path("docs/benchmarks/dense-crossover/small_factors.rs"))'
RAYON_NUM_THREADS=1 /tmp/factor-control/worker /tmp/factor-control/outputs
```
