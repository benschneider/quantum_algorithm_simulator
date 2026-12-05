# H₂ trial generation and CPU use by worker

The [angle batch comparison](angle-batch.md) measures per-lane layout reuse on recorded H₂ trials and verifies the resulting optimizer sequence.

The subsequent [engine comparison](../dense-crossover/real-mass.md) holds the reusable layout and angle buffers fixed and measures the cost of executing the prepared circuit.

December 5, 2026, Apple M1 Max. We repeated the [nine-distance stretch](workspace-current.md) from 0.50 to 2.85 Å for 28 and 60 spatial orbitals (cc-pVTZ and cc-pVQZ). A worker builds its [Ry/CX layout](../../../crates/quantsim_core/src/ry_preparation.rs) once for the padded width. Each new real coefficient vector supplies new angles for the Ry gates. The CX gates and their positions stay fixed. The optional [angle workspace](angle_workspace.py) keeps the arrays used to derive branch angles. Every trial starts in the zero state and executes the whole circuit. The plan is independent of the Hamiltonian.

## Time and memory

Each cell lists **rebuild / reuse layout / reuse layout and angle buffers**. The [matched measurements](workspace-loads.csv) have three runs per mode and worker count, rotating the order of the modes. We repeated the first set of one-worker measurements in isolation after a diagnostic build overlapped the original set. Generation sums angle preparation and binding across all trials and workers. Ready time measures elapsed time with workers initialized. Full time includes startup through receipt of the final geometry, including integral generation, optimization, state preparation and amplitude hashing. Teardown and independent full CI are separate. Times are medians. Peak is the maximum aggregate process RSS sampled every 10 ms across the three runs, including the coordinator and child processes. Shared pages can be counted repeatedly and short peaks missed.

| Orbitals | Workers | Generation (ms) | Ready (s) | Full (s) | Peak (MiB) | Cores used¹ | Assigned¹ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 14.99 / 6.25 / 3.05 | 0.430 / 0.423 / 0.419 | 0.807 / 0.805 / 0.799 | 134 / 133 / 133 | 1.01 | 99.9% |
| 28 | 3 | 18.29 / 8.43 / 4.13 | 0.179 / 0.178 / 0.176 | 0.606 / 0.604 / 0.609 | 363 / 361 / 358 | 2.99 | 99.5% |
| 28 | 5 | 18.93 / 8.73 / 4.13 | 0.128 / 0.130 / 0.123 | 0.556 / 0.558 / 0.551 | 588 / 589 / 587 | 4.49 | 89.4% |
| 28 | 9 | 23.82 / 10.50 / 5.31 | 0.097 / 0.095 / 0.094 | 0.599 / 0.609 / 0.596 | 1020 / 1021 / 1022 | 8.03 | 95.1% |
| 60 | 1 | 53.38 / 19.37 / 13.63 | 3.346 / 3.321 / 3.307 | 3.728 / 3.703 / 3.684 | 318 / 318 / 317 | 1.06 | 100.0% |
| 60 | 3 | 58.62 / 21.94 / 14.98 | 1.371 / 1.375 / 1.375 | 1.798 / 1.821 / 1.801 | 909 / 907 / 910 | 2.99 | 95.2% |
| 60 | 5 | 60.42 / 22.27 / 15.29 | 0.975 / 0.974 / 0.948 | 1.412 / 1.416 / 1.375 | 1489 / 1487 / 1488 | 4.65 | 88.8% |
| 60 | 9 | 84.05 / 28.59 / 20.59 | 0.700 / 0.688 / 0.703 | 1.210 / 1.198 / 1.203 | 2650 / 2646 / 2646 | 8.07 | 92.3% |

At 28 orbitals, layout alone sped up single-worker generation by 2.40× and combining both forms of reuse gave 4.91×. Full elapsed time changed by -9 ms. At 60 orbitals, layout alone sped up single-worker generation by 2.76× and combining both forms of reuse gave 3.92×. Full elapsed time changed by -44 ms. Preparation accounts for a small share of the sweep. The direction of small full-time differences varies across runs and worker counts. Peak memory is similar across preparation modes at fixed concurrency.

## Worker loads

Each geometry worker has a Python process with PySCF and a persistent Rust simulator process. The [queue](trial_sweep.py) dispatches whole distances, starting with the longest bond, and sends the next distance to the next free worker. Dependent trials stay in order within a geometry. Numerical libraries and the native simulator are limited to one thread each. There are nine independent jobs per basis. Worker count remains explicit.

| Orbitals | Workers | Trials per worker | Python process cores | Rust process cores | Time assigned |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 67 | 0.78 | 0.23 | 99.9% |
| 28 | 3 | 22–23 | 2.37 | 0.63 | 99.5% |
| 28 | 5 | 8–15 | 3.55 | 0.94 | 89.4% |
| 28 | 9 | 7–8 | 6.55 | 1.48 | 95.1% |
| 60 | 1 | 74 | 0.79 | 0.27 | 100.0% |
| 60 | 3 | 24–25 | 2.28 | 0.71 | 95.2% |
| 60 | 5 | 8–17 | 3.60 | 1.06 | 88.8% |
| 60 | 9 | 7–9 | 6.47 | 1.59 | 92.3% |

¹ Cores used is summed worker CPU time divided by ready wall time. The second table breaks this down by process for layout and buffer reuse. Each column gives a median, so the components can differ slightly from the median total. Time assigned counts worker time holding a geometry, including waits. Trials per worker gives the full range across workers and repetitions.

Three workers divide the trials nearly evenly in both bases. Five workers finish sooner, although one worker only gets one geometry and the others get two. With nine, each worker takes one geometry. Startup and process memory matter for this batch size. For 28 orbitals five workers give the shortest full time, and nine give the shortest ready time. For 60 orbitals three workers stay below 1 GiB, five finish in 1.375 s using 1,488 MiB, and nine save a further 172 ms while using 1,158 MiB more. These operating points depend on the host and the number of distances. The process breakdown shows that the Python processes, including their numerical libraries, account for most of the CPU time.

## Accuracy and replay

There are 67 trials of 1,024 complex amplitudes and 74 trials of 4,096. Each of the 36 matched pairs of sweeps reproduces all 371,712 amplitudes by ordered SHA-256 digest, including padding and signed zeros before normalization. All 18 final energies per pair match the [previous energies](trial-reference.csv) exactly. The [independent PySCF full-CI reference](workspace-fci.csv) was regenerated byte for byte. Maximum energy differences are 2.96 × 10⁻¹² hartree at 28 orbitals and 2.47 × 10⁻¹² at 60. This tests numerical agreement inside each orbital basis. The finite-basis error relative to the published molecular curve is unchanged. The Python tests verified 72 angle frames byte for byte and checked invalid inputs. The core passed 429 release tests including Ry rebinding.

Use the [sweep and verification commands](workspace-current.md#agreement-and-replay). The load summary checks every worker's trial count and the full configuration matrix.

```sh
h=docs/benchmarks/chemistry-readout
python "$h/workspace_sweep.py" --summary "$h/workspace-loads.csv"
python "$h/workspace_sweep.py" --loads "$h/workspace-loads.csv"
```
