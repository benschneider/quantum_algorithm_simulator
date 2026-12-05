# H₂ trial preparation and worker loads after the grouped updates

December 5, 2026, Apple M1 Max. We repeated the [workspace experiment](workspace-sweep.md) using the current native engine for all three preparation modes. At each of nine H–H distances PySCF supplies the integrals, the optimizer proposes a real trial vector and Quantsim executes its Ry/CX preparation from zero. The two bases encode 784 and 3,600 configurations on 10 and 12 wires. Both are below the 19-wire threshold in the [large group allocation experiment](../dense-crossover/group-growth.md). The results here isolate changes in trial preparation on the same engine.

Each cell lists **rebuild / reuse layout / reuse layout and angle workspace**. The second mode retains the CX positions and updates each physical Ry angle. The third also reuses the arrays that turn coefficients into branch angles. Each worker owns a separate layout and workspace for its basis. Workers take complete geometries from a shared queue, with the longest bond first. This keeps successive optimizer steps for one geometry in their required order. Numerical libraries are limited to one thread per worker.

## Generation, runtime and peak memory

[Raw results and worker assignments](workspace-current.csv) cover three rotations of mode order, with worker counts reversed in the middle round. Generation sums Python angle preparation and Rust binding across trials and workers. Ready time begins after worker initialization. Full time includes startup, integrals, optimization, simulation, hashing and returning the final geometry. Teardown and the independent full-CI run are excluded. Times are medians. Peak is the largest aggregate process RSS sampled at 10 ms across three runs. Shared pages may be counted repeatedly and short peaks may be missed.

| Orbitals | Workers | Generation (ms) | Ready (s) | Full (s) | Peak (MiB) | Cores used¹ | Assigned¹ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 14.93 / 6.30 / 3.02 | 0.430 / 0.425 / 0.419 | 0.812 / 0.808 / 0.795 | 134 / 135 / 134 | 1.01 | 99.9% |
| 28 | 3 | 17.95 / 8.40 / 4.13 | 0.180 / 0.179 / 0.176 | 0.603 / 0.604 / 0.600 | 354 / 356 / 357 | 3.00 | 99.7% |
| 28 | 5 | 18.60 / 8.58 / 4.29 | 0.127 / 0.124 / 0.124 | 0.557 / 0.559 / 0.553 | 585 / 584 / 586 | 4.48 | 89.4% |
| 28 | 9 | 22.63 / 10.44 / 5.60 | 0.095 / 0.097 / 0.088 | 0.600 / 0.602 / 0.603 | 1023 / 1024 / 1022 | 8.01 | 95.1% |
| 60 | 1 | 53.00 / 19.25 / 13.50 | 3.347 / 3.306 / 3.293 | 3.723 / 3.684 / 3.670 | 317 / 316 / 317 | 1.06 | 100.0% |
| 60 | 3 | 58.04 / 22.18 / 14.91 | 1.406 / 1.356 / 1.368 | 1.830 / 1.786 / 1.793 | 910 / 908 / 910 | 2.97 | 94.7% |
| 60 | 5 | 59.29 / 21.92 / 15.08 | 0.963 / 0.959 / 0.965 | 1.389 / 1.385 / 1.393 | 1485 / 1488 / 1484 | 4.60 | 89.3% |
| 60 | 9 | 88.44 / 29.60 / 23.85 | 0.705 / 0.709 / 0.723 | 1.202 / 1.201 / 1.239 | 2649 / 2649 / 2648 | 7.93 | 93.4% |

¹ For layout and workspace, cores used is total worker CPU time divided by ready wall time, including native subprocesses. Assigned is the fraction of available worker time holding a geometry, including waits. Both are medians.

Layout alone sped up single-worker generation by 2.37× and 2.75× at 28 and 60 orbitals. With angle buffers the factors were 4.94× and 3.93×. Full time fell by 17 and 53 ms, respectively, with effectively unchanged memory. Generation is a small part of the sweep. At nine workers the full times increased by 3 and 37 ms despite faster generation. Three repetitions on one host give limited evidence for differences of this size.

With reuse, three workers consistently split the trials 22/22/23 and 24/25/25, in varying order. They averaged about three active cores in both bases. For a fresh 28-orbital sweep, five workers finished fastest, in 0.553 s. For 60 orbitals, three workers stayed below 1 GiB and finished in 1.793 s. Five took 1.393 s at 1,484 MiB. Nine saved a further 154 ms with 1,164 MiB more memory. Worker count remains explicit. The queue handles nine geometries, so these results depend on batch size as well as startup and memory costs.

## Agreement and replay

Each pair of sweeps covers 67 trials at 28 orbitals and 74 at 60. All 36 pairs reproduced the ordered SHA-256 digests of all 371,712 complex amplitudes per pair, including padding and signed zeros before normalization. All 18 final energies per pair were identical to the [original results](trial-reference.csv). A separate fresh PySCF full-CI calculation reproduced the [saved reference CSV](workspace-fci.csv) byte for byte. Maximum differences between trial energies and full CI were 2.96 × 10⁻¹² and 2.47 × 10⁻¹² hartree respectively. The check is within each finite basis. The frame tests also matched 72 sets of angle bytes and checked rejection of invalid inputs.

Use the [original environment](workspace-sweep.md#checks-and-replay). The summary checks that the sweep contains all configurations and every worker handled trials.

```sh
h=docs/benchmarks/chemistry-readout
python "$h/test_angle_workspace.py"
python "$h/trial_sweep.py" build /tmp/h2-workers
python "$h/workspace_sweep.py" /tmp/h2-workers > /tmp/h2.csv
python "$h/workspace_sweep.py" --summary /tmp/h2.csv
python "$h/workspace_sweep.py" --fci
```
