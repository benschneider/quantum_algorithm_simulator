# Finding the largest amplitude during separability checks

December 4, 2026. Four-second macOS stack samples on one native worker attributed 867 of 2,950 H₂ samples (29%) and 1,001 of 3,000 mixed-circuit samples (33%) to the singleton split routine. The H₂ case repeated public amplitude readout on the final cc-pVQZ trial at 0.75 Å. The mixed case repeated explicit grouped evolution on the 12-qubit circuit with seed 311. The baseline already used pair updates at all widths. [Previous measurements](small-factors.md)

After a gate joins wires, the grouped solver looks for a wire whose two rows of amplitudes are proportional. Its pivot is the last amplitude with maximal squared magnitude. The new scan keeps four independent candidates, one for each index modulo four. It combines the candidates by comparing squared magnitude first and index second. This selects the same pivot even across ties. Groups have a power-of-two size of at least four. Each row check inserts the selected wire bit into a sequence of shorter addresses, visiting the original row in ascending order. The check still requires exact equality at every entry before separating the wire. Both changes need constant auxiliary storage. [Implementation](../../../crates/quantsim_core/src/core/grouped/split.rs)

| Variant | H₂ trial (ms) | Mixed circuit (ms) |
|---|---:|---:|
| Previous split | 47.329 | 1.149 |
| Direct row addresses | 47.138 | 1.103 |
| Four pivot candidates | 36.949 | 0.905 |
| Both changes | 36.789 | 0.860 |

Exploratory native timings are medians of three runs with 15 H₂ or 500 mixed evaluations per run. A separate trial fusing normalization and pivot search for small factors raised the H₂ time from 36.82 to 37.48 ms and the mixed time from 0.860 to 0.867 ms. The retained implementation uses fusion at the existing native threshold of 16 wires.

## Mixed circuit controls

The first seven widths reuse the three-prefix fixture and six paired repetitions. The 18- and 20-wire controls use the same gate generator and seeds at final depth, with three paired repetitions at each thread count. All builds ran on macOS arm64. Times below are medians over repetitions and seeds of complete circuit evolution, excluding export. [Fixture and replay](small-factors.md) · [Raw samples](pivot-search-mixed.csv)

| Qubits | Threads | Before (ms) | After (ms) |
|---:|---:|---:|---:|
| 2 | 1 | 0.019 | 0.020 |
| 4 | 1 | 0.023 | 0.023 |
| 8 | 1 | 0.094 | 0.081 |
| 10 | 1 | 0.312 | 0.246 |
| 12 | 1 | 1.153 | 0.882 |
| 15 | 1 | 9.179 | 7.096 |
| 16 | 1 | 14.375 | 12.842 |
| 18 | 1 | 49.159 | 43.331 |
| 20 | 1 | 197.273 | 169.468 |
| 18 | 4 | 24.864 | 21.356 |
| 20 | 4 | 76.898 | 67.312 |

All 933,300 amplitudes and 16,128 seeded shots in the 63 small prefixes matched their respective native and WebAssembly baselines byte for byte. The six wider native cases add 3,932,160 amplitudes and 1,536 shots. The binary output hashes matched across builds and worker counts.

In Node 22.16.0, the release WebAssembly modules took 0.223 → 0.173 ms at 8 wires, 2.412 → 1.575 ms at 12 and 37.938 → 24.845 ms at 16. These timings include circuit construction, evolution, full amplitude export and 256 seeded shots. They are medians across the three seeds and four alternating rounds after two warm-up rounds. Each observation averages 50, 8 or 1 executions at the respective widths.

## H₂ sweep

The native column sums the worker time in the amplitude API. Sweep time includes launching processes and collecting the final result across nine geometries. Entries average two matched runs in opposite orders. Peak RSS is the larger observed sum across the process tree, sampled every 10 ms. The same 371,712 trial amplitudes matched byte for byte at each worker count, and all 18 final energies matched exactly. [Sweep method](../chemistry-readout/trial-sweep.md) · [Raw samples](pivot-search-h2.csv)

| Orbitals | Workers | Sweep before / after (s) | Native before / after (s) | Peak before / after (MiB) |
|---:|---:|---:|---:|---:|
| 28 | 1 | 0.946 / 1.036 | 0.205 / 0.167 | 140 / 141 |
| 28 | 4 | 0.662 / 0.653 | 0.219 / 0.183 | 489 / 498 |
| 28 | 9 | 0.626 / 0.613 | 0.235 / 0.191 | 1057 / 1058 |
| 60 | 1 | 6.525 / 5.820 | 3.106 / 2.401 | 481 / 481 |
| 60 | 4 | 2.575 / 2.370 | 3.338 / 2.612 | 1849 / 1852 |
| 60 | 9 | 1.593 / 1.477 | 3.518 / 2.715 | 4128 / 4125 |

The single-worker 28-orbital case had higher average launch-to-result time. Its native calls were faster in both runs, while startup varied between runs. The timings with workers already loaded are available in the CSV.

For a paired replay, build both workers from the same checkout, restoring only `grouped/split.rs` to its d845f84 version in the baseline copy. To reproduce the wide controls, use widths 18 and 20 and final depth in the mixed fixture. Set `RAYON_NUM_THREADS` to 1 or 4. Compare the raw output files across builds and thread counts.
