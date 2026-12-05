# Sharing ordered sums during Ry updates

The [reusable layout](trial-sweep.md) keeps every CX and Ry slot fixed. The [Walsh transform](angle-updates.md) certifies most new angles, but cancellation can require ordered summation to reproduce the original f32 bits. The first comparison isolates reuse during that last step. [Packing uncertain rows](#packing-uncertain-rows) describes the current implementation and measurements. Both builds use the same layout, transform, rounding check and simulator.

## When can a sum be reused?

For an aligned tile of 256 branch angles, split the branch and Walsh row indices into high bits and eight low bits. The sign at each branch is determined by the parity of the bitwise intersection of the two indices. The high bits give one sign for the entire tile. The low bits give the signs within it. At a fixed tile position, identical low row bits, high parity and incoming f64 bits reproduce each addition and therefore the outgoing bits. This applies independently to the four rows in a group. A miss executes those additions in their original order. Different rows may visit the tile with different incoming sums, even on a periodic input.

The plan visits pending groups in bit-reversed order so rows with common low bits are adjacent. It keeps the last transfer for each tile position and parity. The cache expires after one layer, so changes between trials are always seen. The heuristic enables caching at four tiles and above when more than one eighth of the groups need ordered sums. These thresholds have not been tuned across machines. Worst-case time remains quadratic. On a 64-bit target at 16 qubits the largest layer needs 18 KiB of transfer records and up to 64 KiB of pending indices, in addition to the persistent 512 KiB of transform scratch.

## Binding time

Median milliseconds for one 16-qubit update, four paired runs in alternating order on macOS arm64. The perturbation changes one entry of the periodic sequence by 10⁻¹¹. Paired inputs repeat each random value twice within the layer. Almost uniform inputs add noise of order 10⁻¹² to one. The same 611,478 stored rotations matched bit for bit in native Rust and WebAssembly across seven cases at widths 6, 8, 10, 12, 14 and 16. A separate regression compares every output of a 1,024-entry layer directly with the scalar formula after edits at tile boundaries. [Samples](ordered-tiles.csv) · [Fixture](angle_updates.rs)

| Input | Direct fallback (ms) | With reuse (ms) |
|---|---:|---:|
| random | 17.033 | 17.191 |
| sparse | 0.879 | 1.050 |
| repeated | 338.951 | 37.439 |
| wide-range | 6.475 | 6.519 |
| perturbed | 338.990 | 110.520 |
| paired | 338.982 | 230.358 |
| almost-uniform | 339.760 | 230.996 |

## H₂ stretch

Mean launch-to-result time across two matched nine-geometry sweeps in opposite orders. Peak memory is the larger sum of resident memory sampled across processes at 10 ms intervals. Synthesis includes branch angles and binding, summed across workers. All 141 trials reproduced the saved SHA-256 digests covering 371,712 complex amplitudes, and all 18 energies matched exactly for each worker count. [Samples and worker loads](ordered-tiles-h2.csv) · [Original layout comparison](trial-sweep.md)

| Orbitals | Workers | Synthesis before / after (ms) | Sweep before / after (s) | Peak before / after (MiB) |
|---:|---:|---:|---:|---:|
| 28 | 1 | 6.3 / 6.3 | 0.885 / 1.021 | 137 / 141 |
| 28 | 4 | 8.1 / 8.0 | 0.633 / 0.632 | 484 / 491 |
| 28 | 9 | 9.4 / 9.8 | 0.609 / 0.602 | 1054 / 1059 |
| 60 | 1 | 18.2 / 19.0 | 5.420 / 5.447 | 480 / 478 |
| 60 | 4 | 19.6 / 20.1 | 2.237 / 2.224 | 1855 / 1852 |
| 60 | 9 | 26.0 / 26.9 | 1.450 / 1.444 | 4126 / 4128 |

A separate instrumented run counted pending groups in each eligible layer. The 28-orbital circuit has at most 512 branches per layer. At 60 orbitals, the largest counts across all 74 trials were two pending groups at 1,024 branches and three at 2,048, below the respective activation thresholds of 33 and 65. Thus H₂ exercises the layout and transform without activating the tile cache. The 28-orbital single-worker sweep varied most at startup, with mean time after startup of 0.505 s before and 0.515 s after. Two runs give limited precision for small differences.

At 60 orbitals the four workers processed 17, 17, 17 and 23 trials in both final runs. Nine workers each took one geometry. Moving from four to nine saved 0.78 s and added 2,276 MiB of peak resident memory. At 28 orbitals the same change saved 30 ms and added 568 MiB. Four workers are a practical choice for this nine-point sweep when memory matters.

To replay the extended angle fixtures, follow the [runner build](angle-updates.md#replay) and append `extended` after the output filename. Compare output bytes across builds. The [trial sweep](trial-sweep.md#verification-and-replay) checks the saved digests and energies when run with worker counts `1 4 9`. The H₂ timing runs preceded a lint cleanup inside the tile loop, which the instrumented run confirmed was inactive throughout.

## Packing uncertain rows

In the largest 16-qubit layer, 405 of 8,192 groups in the random fixture and five in the sparse fixture required ordered summation. The four-row implementation recomputed every row in each such group. The current version marks uncertain rows individually with a bit mask. It packs up to 16 of them into a batch and reads each branch once per batch. A table of signs for offsets within a block of 32 is combined with the block sign by XOR. Each row still adds the same signed inputs in the same order. No tolerance enters the decision. Fewer than 128 branches use the old four-row loop.

If more than three quarters of the rows in a layer of at least 1,024 branches are uncertain, the same summation routine works on aligned batches of 16 with the tile cache above. The mask lets the traversal enumerate groups directly in the desired order, without sorting. Only pending rows are written back. This density threshold is a runtime heuristic. It keeps pairs of equal inputs, which tend to cancel in every other row, on the packed path. At 16 qubits the largest mask is 4 KiB. The tiled path adds 66 KiB of heap records on a 64-bit target and a 32 KiB sign table, while the scattered path needs a 4 KiB sign table. Transform scratch remains 512 KiB. Worst-case work remains quadratic.

Eight matched release runs per build, alternating order, median time per update in milliseconds. All 611,478 f32 angles agreed bit for bit with the prior build, including the WebAssembly replay. The 10-qubit random fixture rose from 7.71 to 8.43 µs and the 12-qubit sparse fixture from 33.2 to 34.1 µs. Packing incurs setup cost with few pending rows. [All widths](packed-rows.csv)

| 16-qubit input | Four-row groups (ms) | Packed (ms) |
|---|---:|---:|
| random | 17.212 | 2.428 |
| sparse | 1.053 | 0.834 |
| repeated | 37.443 | 17.994 |
| wide-range | 6.518 | 1.375 |
| perturbed | 110.428 | 52.567 |
| paired | 231.942 | 66.272 |
| almost-uniform | 234.502 | 85.869 |

### Warm updates by density

The harness selects entries with a seeded pseudorandom mask at the indicated target fractions. The sparse control keeps every 71st entry. Each 16-qubit case runs one warmup and 12 timed updates of the same angles. Medians cover four alternating runs for each of seeds 311 and 719. Each build compiled its preparation module alongside the runner against the same release library. The three builds produced identical bytes for all 917,490 stored f32 angles. Append `density 311` or `density 719` after the output filename in the [runner command](angle-updates.md#replay). [Samples](packed-rows-density.csv)

| Input fraction | Four direct (ms) | Four with tiles (ms) | Packed (ms) |
|---|---:|---:|---:|
| sparse | 0.918 | 1.032 | 0.779 |
| 1/1024 | 0.751 | 0.869 | 0.709 |
| 1/128 | 0.840 | 0.937 | 0.763 |
| 1/32 | 0.969 | 1.107 | 0.794 |
| 1/8 | 1.526 | 1.552 | 0.840 |
| 1/2 | 3.853 | 3.908 | 1.077 |
| random | 12.578 | 12.610 | 1.986 |

### Molecular check after packing

Two paired sweeps, same protocol and stored reference as above. Every worker configuration matched the original 371,712 complex amplitudes by digest and all 18 final energies exactly. [Samples](packed-rows-h2.csv)

| Orbitals | Workers | Synthesis before / after (ms) | Sweep before / after (s) | Peak before / after (MiB) |
|---:|---:|---:|---:|---:|
| 28 | 1 | 6.2 / 6.3 | 0.879 / 1.020 | 137 / 137 |
| 28 | 4 | 7.9 / 8.3 | 0.643 / 0.633 | 487 / 491 |
| 28 | 9 | 9.7 / 10.5 | 0.599 / 0.611 | 1059 / 1058 |
| 60 | 1 | 18.8 / 19.2 | 5.422 / 5.462 | 481 / 482 |
| 60 | 4 | 19.9 / 21.0 | 2.243 / 2.229 | 1852 / 1853 |
| 60 | 9 | 27.5 / 28.7 | 1.449 / 1.462 | 4129 / 4131 |
