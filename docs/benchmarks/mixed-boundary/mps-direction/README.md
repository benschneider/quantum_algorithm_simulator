# Choosing a direction for MPS batch lookup

The public circuit lookup and prepared MPS readout can start at either end of the paired-site chain. Consecutive basis integers vary mainly at the low wires. When those wires come first in site order, a right-to-left traversal contracts their common high-wire suffix once. Batches with common leading site digits typically benefit from left-to-right traversal. Either traversal writes amplitudes in caller order.

After terminal wire remapping, Quantsim samples up to 32 addresses in each of up to three 256-request windows. At each site it counts distinct digit sequences from each end and weights them by the product of the two local bond dimensions. It picks one direction for the whole batch, so duplicates spanning windows get the same floating-point result. The 256-request execution window bounds temporary storage. A tie selects the prefix. [Selector and contraction kernels](../../../../crates/quantsim_core/src/core/paired_site/batch.rs)

On the M1 Max, the column-oriented matrix–vector multiply was cheaper than the forward row–matrix multiply on large bonds, even when addresses shared little work. We calibrated the relative cost on separate 48- and 96-qubit scattered batches at maximum bonds 2, 4, 8 and 16. For example, at 96 qubits the forced prefix and suffix medians were 1.25 and 1.89 ms at bond 8, and 6.26 and 3.19 ms at bond 16. The ARM64 estimate uses a prefix weight of 4 and a suffix weight of 2 where both local bonds reach 16, or 5 elsewhere. Other targets use equal weights. These are estimates fitted on one machine. [Calibration trials](calibration.csv)

## Matched results

The same gates, addresses, request order, worker and single-worker release settings as the earlier prefix experiment. Each cell gives **forced prefix / forced suffix / automatic** medians over six fresh processes on an Apple M1 Max. Prepared lookup includes direction selection. Public end-to-end includes planning, evolution and returning all amplitudes. RSS is the public process high-water mark in MiB, including its executable and input. Shot verification runs in separate processes. Timings exclude input parsing and output file writes. [Previous scalar comparison](../mps-prefix/README.md) · [Trial data](trials.csv)

| Qubits | Max bond | Queries | Layout | Auto | Prepared lookup (ms) | Public end to end (ms) | Peak RSS (MiB) |
|---:|---:|---:|---|---|---:|---:|---:|
| 64 | 16 | 256 | site-prefix | prefix | 0.071 / 1.949 / 0.080 | 4.090 / 5.845 / 4.004 | 3.93 / 3.89 / 3.85 |
| 64 | 16 | 256 | contiguous | suffix | 3.927 / 0.060 / 0.072 | 7.754 / 4.005 / 3.986 | 3.92 / 3.87 / 3.78 |
| 64 | 16 | 256 | scattered | suffix | 3.758 / 1.986 / 1.988 | 7.833 / 5.978 / 5.933 | 3.91 / 3.88 / 3.79 |
| 64 | 16 | 256 | eight-clusters | prefix | 0.178 / 1.918 / 0.182 | 4.259 / 5.865 / 4.090 | 3.95 / 3.88 / 3.79 |
| 256 | 16 | 256 | site-prefix | prefix | 0.180 / 8.457 / 0.172 | 17.933 / 25.456 / 17.231 | 6.84 / 6.84 / 6.52 |
| 256 | 16 | 256 | contiguous | suffix | 16.594 / 0.139 / 0.157 | 34.206 / 17.024 / 17.212 | 6.88 / 6.84 / 6.50 |
| 256 | 16 | 256 | scattered | suffix | 16.417 / 8.543 / 8.604 | 34.382 / 25.627 / 25.586 | 6.87 / 6.83 / 6.20 |
| 65 | 2 | 256 | site-prefix | prefix | 0.043 / 0.144 / 0.050 | 0.157 / 0.254 / 0.165 | 2.84 / 2.80 / 2.79 |
| 65 | 2 | 256 | contiguous | suffix | 0.134 / 0.040 / 0.047 | 0.247 / 0.153 / 0.157 | 2.81 / 2.82 / 2.80 |
| 65 | 2 | 256 | scattered | prefix | 0.138 / 0.149 / 0.139 | 0.262 / 0.257 / 0.248 | 2.82 / 2.80 / 2.81 |
| 64 | 16 | 2048 | site-prefix | prefix | 1.323 / 15.682 / 1.384 | 5.410 / 19.585 / 5.407 | 4.19 / 4.12 / 4.03 |
| 64 | 16 | 2048 | contiguous | suffix | 29.919 / 1.013 / 1.010 | 34.058 / 4.974 / 4.985 | 4.17 / 4.12 / 4.08 |
| 64 | 16 | 2048 | scattered | suffix | 29.636 / 15.677 / 15.594 | 33.580 / 19.387 / 19.517 | 4.17 / 4.13 / 4.05 |

The automatic choice agreed with the lower forced prepared median in all 13 cases. The selector has a measurable cost on cheap prefix batches. At bond 2, the 65-qubit site-prefix lookup moved from 43 to 50 µs. On the 256-qubit contiguous batch the prepared lookup improved by 106×, while circuit preparation limited the public improvement to 1.99×. RSS differences include executable and allocator variation.

## Consecutive addresses in ascending order

The matched table shuffles request order within each layout. For this check we sorted the same consecutive integers and repeated the six-process comparison. Automatic lookup selected suffix for all four batches, and the shot streams reproduced the shuffled cases byte for byte. At 2,048 queries the sorted order keeps more shared high bits within each window. [Timings](ascending/trials.csv) · [Accuracy and shot digests](ascending/checks.csv)

| Qubits | Queries | Prepared prefix / auto (ms) | Public prefix / auto (ms) | Peak RSS prefix / auto (MiB) |
|---:|---:|---:|---:|---:|
| 64 | 256 | 3.738 / 0.072 | 7.871 / 4.027 | 3.91 / 3.79 |
| 256 | 256 | 16.495 / 0.133 | 34.265 / 17.131 | 6.82 / 6.79 |
| 65 | 256 | 0.135 / 0.043 | 0.247 / 0.167 | 2.80 / 2.79 |
| 64 | 2,048 | 30.147 / 0.423 | 34.396 / 4.440 | 4.19 / 4.01 |

## Amplitudes and shots

Across the 8,704 benchmark addresses, all prefix results matched the archived scalar amplitude bytes. Switching direction reassociated complex products. Of the automatic results, 5,372 differed in floating-point bytes. The largest absolute and relative differences from prefix were 3.56 × 10⁻²⁴ and 1.64 × 10⁻¹³, respectively. Every timed output reproduced its route's verification digest. Public and prepared batches returned identical bytes within each route. The 256 ordered full-register shots at each of seeds 42, 159 and 1027 matched across all builds and both entry points, including the archived shot digests. Shots are drawn after lookup from the full authored MPS. [Per-case errors and digests](checks.csv)

An independent dense Qulacs check covered all 65,536 amplitudes at 16 qubits and 768 requested amplitudes at 20 qubits. Both prefix and automatic lookup agreed with Qulacs to a maximum absolute difference of 2.22 × 10⁻⁹ at 16 qubits and 4.17 × 10⁻¹⁰ at 20. Native regression tests exercise both direction choices on a complex MPS with unequal bonds and preserve ordered duplicates under terminal remapping across an odd 129-qubit register. [Dense reference results](reference.csv)

## Replay

Use the same release worker source and build procedure as the previous MPS comparison, passing `--cfg shared_mps` for each worker. Keep a copy of the prefix-only worker before rebuilding. To force a direction in a disposable build of the current source, replace the `let suffix = state.prefers_suffix(...)` assignment in `AmplitudeReadout::batch_values` with `let suffix = false;` or `let suffix = true;`. The automatic worker uses the shipping selector. The script rotates the timing order, verifies shot streams separately, then runs the independent dense check using Qulacs and NumPy.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python docs/benchmarks/mixed-boundary/mps_direction_trials.py /path/to/prefix/worker /path/to/suffix/worker /path/to/auto/worker /tmp/mps-direction
```
