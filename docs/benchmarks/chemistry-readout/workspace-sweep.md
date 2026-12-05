# Preparing H₂ trials with one layout and angle workspace per worker

The [contiguous real amplitude comparison](../dense-crossover/real-runs.md) measures the subsequent native grouped update on H₂ and mixed circuits.

December 5, 2026. Nine H–H separations from 0.50 to 2.85 Å in each basis. The two-electron configurations in 28 spatial orbitals (cc-pVTZ) occupy 784 entries padded to 10 wires. For 60 orbitals (cc-pVQZ) there are 3,600 entries padded to 12 wires. The [original experiment](trial-sweep.md) describes the optimizer and stopping rule.

## What is reused

Each cell lists three modes in order. **Rebuild** constructs the Ry/CX circuit for every trial. **Layout** retains the [Rust preparation plan](../../../crates/quantsim_core/src/ry_preparation.rs) and rewrites its physical Ry angles. **Layout and workspace** also retains the [Python arrays](angle_workspace.py) used to derive branch angles from each trial vector. This last change applies to any real vector of the planned length. It squares the padded vector once, reduces each contiguous subtree in the previous order, keeps signed components at the leaves and writes all branch angles into a single buffer. The worker sends that buffer before overwriting it. Storage for these arrays is about 40 KiB per worker at 28 orbitals and 160 KiB at 60. The Rust plan and gate execution are unchanged from the [preceding comparison](layout-loads.md). Every trial evolves from the zero state.

## Generation, wall time and memory

Medians of three runs per configuration, rotating the three preparation modes and reversing worker counts in the middle run. Generation is the sum of Python frame preparation and Rust binding time across workers. Ready time starts once all processes are initialized. Full time includes startup through receipt of the last geometry, excluding teardown. Peak is the maximum aggregate RSS sampled across the three runs, including the coordinator, Python workers and Rust processes. The 10 ms sampling period can miss short peaks and shared pages can be counted repeatedly. Full times include the chemistry calculation and verification. [Raw runs and per-worker loads](workspace-sweep.csv)

| Orbitals | Workers | Generation (ms) | Ready (s) | Full (s) | Peak (MiB) | CPU cores used¹ | Assigned¹ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 15.13 / 6.30 / 3.00 | 0.454 / 0.443 / 0.437 | 0.832 / 0.824 / 0.820 | 139 / 138 / 134 | 1.01 | 99.9% |
| 28 | 3 | 18.04 / 8.44 / 4.14 | 0.188 / 0.183 / 0.182 | 0.615 / 0.608 / 0.608 | 359 / 355 / 363 | 2.99 | 99.5% |
| 28 | 5 | 18.49 / 8.54 / 4.21 | 0.132 / 0.128 / 0.130 | 0.559 / 0.564 / 0.560 | 587 / 582 / 586 | 4.50 | 90.2% |
| 28 | 9 | 23.18 / 10.40 / 5.17 | 0.102 / 0.095 / 0.092 | 0.608 / 0.597 / 0.590 | 1,022 / 1,024 / 1,022 | 8.28 | 96.2% |
| 60 | 1 | 52.83 / 19.29 / 13.57 | 3.645 / 3.645 / 3.619 | 4.034 / 4.023 / 3.998 | 317 / 317 / 316 | 1.06 | 100.0% |
| 60 | 3 | 57.82 / 21.08 / 15.24 | 1.468 / 1.474 / 1.465 | 1.894 / 1.900 / 1.901 | 909 / 906 / 905 | 2.98 | 95.4% |
| 60 | 5 | 58.55 / 21.64 / 15.21 | 1.042 / 1.019 / 1.023 | 1.469 / 1.447 / 1.457 | 1,489 / 1,490 / 1,492 | 4.65 | 89.2% |
| 60 | 9 | 90.45 / 28.82 / 21.31 | 0.736 / 0.750 / 0.708 | 1.237 / 1.258 / 1.203 | 2,652 / 2,646 / 2,645 | 8.41 | 95.7% |

¹ Layout and workspace only. CPU cores used is the sum of user and system CPU seconds for the worker processes, including their native subprocesses, divided by ready wall seconds. The snapshots bracket dispatch and completion, excluding the coordinator. This measures average concurrent CPU usage, including any library threads. Assigned is the fraction of available worker time spent holding a geometry, including waits. Both are medians. Each worker owns its buffers, requests one numerical thread per library, and takes the next complete geometry from a shared queue with stretched bonds first. Trials within one geometry depend on preceding residuals. All workers received jobs in every run. Five workers share nine geometries unevenly. Nine each receive one and replicate the chemistry workspace nine times.

With one worker, retaining the layout speeds generation by 2.40× and 2.74× for 28 and 60 orbitals respectively. Reusing the angle workspace raises those factors to 5.04× and 3.89×. At 60 orbitals, the two changes save about 39 ms of generation per stretch. The full single-worker sweep changes from 4.034 s to 3.998 s. At three workers the full time increases by 7 ms. Generation improves in every configuration, with small, variable differences in full time and peak RSS. Three repetitions on one machine give limited evidence about differences of a few milliseconds.

For a fresh nine-distance sweep at 28 orbitals, five workers finish fastest (0.560 s). Nine give the shortest time after startup (0.092 s). At 60 orbitals three workers use 905 MiB, average 2.98 busy cores and finish in 1.901 s. Five take 1.457 s at 1,492 MiB. Nine take 1.203 s at 2,645 MiB. The extra four workers save 254 ms at the cost of 1,153 MiB. The worker count stays explicit so callers can choose for their memory budget. RSS measurements provide guidance for this workload and host. They do not enforce a memory cap.

At 60 orbitals the three-worker queue consistently splits 74 trials into 24, 25 and 25. At five workers one worker finishes after nine trials and the others perform 15–17 each. With nine workers each gets 7–9 trials. The summed wall time inside the integral transforms grows from 0.891 s at one worker to 2.022 s at nine, even as the nine transforms overlap. With one worker the public native amplitude call accounts for 1.162 s, about 86 times the cost of generation after reuse. This is the largest measured single stage and a useful target for a subsequent engine profile.

## Checks and replay

All 72 sweeps verified the ordered SHA-256 digests of complete complex amplitude arrays before normalization, including padding and signed zeros, and the exact final energies against the [saved results](trial-reference.csv). One pass through both bases covers 67 + 74 trials, 371,712 complex amplitudes and 18 final energies. [Fresh independent full-CI results](workspace-fci.csv) use the same finite orbital bases. The maximum energy differences are 2.96 × 10⁻¹² hartree at 28 orbitals and 2.47 × 10⁻¹² hartree at 60, with a maximum independent eigenstate residual of 6.77 × 10⁻¹¹ hartree. This checks numerical agreement within each basis. Physical accuracy also depends on the orbital basis and Hamiltonian. The [frame tests](test_angle_workspace.py) compare the complete angle bytes across 72 frames of varying size, signs, sparsity and dynamic range, and check that an invalid input preserves the last frame. Exact byte comparisons are specific to the numerical libraries on this host.

Apple M1 Max, Python 3.13.2, NumPy 2.3.5, PySCF 2.10.0, psutil 7.0.0. Use the [trial environment](trial-sweep.md#verification-and-replay). A bare worker count now uses layout and workspace. Use cached:N for the previous layout-only mode and rebuild:N for the baseline. H2_LOAD=1 adds process CPU times to the trial driver. The matched sweep sets this and enables profiling for every mode.

```sh
h=docs/benchmarks/chemistry-readout
python "$h/test_angle_workspace.py"
python "$h/trial_sweep.py" build /tmp/h2-workers
python "$h/workspace_sweep.py" /tmp/h2-workers
python "$h/workspace_sweep.py" --fci
```
