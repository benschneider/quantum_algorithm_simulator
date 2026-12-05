# Rebinding Ry angles and scheduling bond distances

The [workspace and CPU load comparison](workspace-sweep.md) measures the current driver. For replay of the layout-only runs below, replace bare worker counts N with `cached:N`.

December 5, 2026. Recheck of the [H₂ trial sweep](trial-sweep.md) with the [bounded integral workspace](operator-layout.md). Both modes use the current Rust solver, native angle synthesis, persistent processes, and the same dynamic geometry queue. Rebuild constructs the Gray-code Ry/CX circuit from each trial's branch angles. Reuse builds the circuit once per worker and overwrites the Ry parameters, retaining its CX operations, targets, parameter locations and scratch space. Both start each trial in the zero state and execute the entire circuit. No amplitudes carry over. The [preparation plan](../../../crates/quantsim_core/src/ry_preparation.rs) works for real vectors with the same padded width.

## Recheck after the block planner update

December 5, 2026. The same commands below were run again after the [block planner update](../dense-crossover/order-search.md). Both modes use the updated solver. This comparison isolates layout reuse within that build. Each cell gives rebuild / reuse, using the timing and memory definitions below. Assigned time covers the reuse runs. [Raw measurements](layout-loads-planner.csv)

| Orbitals | Workers | Generation (ms) | Ready (s) | Full (s) | Peak (MiB) | Assigned |
|---:|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 15.13 / 6.31 | 0.460 / 0.437 | 1.237 / 0.821 | 134 / 133 | 99.9% |
| 28 | 3 | 17.86 / 8.46 | 0.185 / 0.182 | 0.606 / 0.606 | 355 / 357 | 99.6% |
| 28 | 5 | 18.62 / 8.35 | 0.131 / 0.129 | 0.556 / 0.556 | 586 / 587 | 89.3% |
| 28 | 9 | 22.79 / 10.29 | 0.098 / 0.093 | 0.601 / 0.598 | 1,021 / 1,021 | 94.7% |
| 60 | 1 | 52.61 / 18.72 | 3.629 / 3.618 | 4.007 / 3.997 | 313 / 317 | 100.0% |
| 60 | 3 | 56.86 / 21.83 | 1.440 / 1.483 | 1.863 / 1.903 | 907 / 902 | 95.9% |
| 60 | 5 | 59.26 / 21.70 | 1.023 / 1.025 | 1.449 / 1.454 | 1,490 / 1,479 | 88.5% |
| 60 | 9 | 88.33 / 29.15 | 0.750 / 0.718 | 1.248 / 1.233 | 2,644 / 2,639 | 95.5% |

Every configuration reproduced the ordered amplitude digests and final energies for all nine distances per basis. The independent full-CI energies are the saved reference. All workers received trials. At fixed worker count the memory footprint is similar in both modes. The raw samples separate startup from the work after initialization. Small changes in full sweep time are difficult to resolve with two runs.

## Earlier time and peak memory

Rebuild / reuse for nine distances from 0.50 to 2.85 Å. Generation is the sum of branch angle calculation, frame preparation and binding time across workers. Ready wall time starts after initialization. Full wall time includes process startup, plan creation, integral preparation, optimization, amplitude evaluation and hashing up to receipt of the last geometry. Times are means of two sweeps in opposite orders. Peak is the larger sampled process-tree RSS across the runs, including PySCF and Quantsim. Sampling every 10 ms may miss short peaks and count shared pages multiple times. These short sweeps on one M1 Max limit the precision of small differences. [Raw timings and per-worker assignments](layout-loads.csv)

| Orbitals | Workers | Generation (ms) | Ready (s) | Full (s) | Peak (MiB) | Assigned with reuse |
|---:|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 15.01 / 6.25 | 0.461 / 0.441 | 0.962 / 0.823 | 133 / 133 | 99.9% |
| 28 | 3 | 18.00 / 8.47 | 0.188 / 0.183 | 0.611 / 0.609 | 357 / 358 | 99.7% |
| 28 | 5 | 18.43 / 8.58 | 0.131 / 0.128 | 0.559 / 0.563 | 585 / 585 | 89.8% |
| 28 | 9 | 22.36 / 10.67 | 0.099 / 0.100 | 0.604 / 0.608 | 1019 / 1016 | 96.1% |
| 60 | 1 | 52.91 / 19.00 | 3.677 / 3.635 | 4.057 / 4.017 | 316 / 316 | 100.0% |
| 60 | 3 | 57.34 / 20.78 | 1.461 / 1.451 | 1.886 / 1.875 | 906 / 903 | 96.1% |
| 60 | 5 | 61.77 / 20.89 | 1.065 / 1.032 | 1.504 / 1.461 | 1487 / 1486 | 88.4% |
| 60 | 9 | 84.46 / 28.43 | 0.736 / 0.722 | 1.241 / 1.215 | 2647 / 2638 | 95.0% |

## Worker loads

With one worker, layout reuse cuts generation by 58% at 28 orbitals and 64% at 60. In the larger basis, generation is only 1.3% of the original launch-to-result time, so the saving is modest across the full sweep. In the smaller basis the difference in startup time dominates the observed wall-time change. Memory at a fixed worker count is similar in both modes.

Three workers completed 24–25 trials each at 60 orbitals in both reuse runs, spending 96% of their available time assigned a geometry. This configuration fits below 1 GiB in the measured sweep. Five workers finish in 1.461 s with 1,486 MiB. Nine save a further 0.246 s for 1,152 MiB more peak RSS. At 28 orbitals, five workers gave the lowest measured full time. Nine gave the lowest time once initialized. These counts are specific to the nine distances and the host. The worker count remains explicit.

Workers take complete distances, starting with stretched bonds that typically take more iterations. Finishing a distance releases the worker to pick up the next one. Each worker keeps one circuit plan and runs one numerical thread at a time. Trials within a distance depend on previous residuals. Three workers can take three distances each, five typically take one or two, and nine take one each. Assigned time is the fraction of available time after initialization during which a worker holds a geometry, including waits. The raw data includes each worker's trial count and assigned seconds. More workers replicate integral storage. The [native tile comparison](../dense-crossover/resume-mass.md) investigates parallelism within larger circuits. H₂ uses 10 and 12 wires, below the 16-wire threshold.

## Accuracy and replay

All runs match the [saved reference](trial-reference.csv) for every distance. SHA-256 covers all complex amplitude bytes, including padding and signed zeros, before normalization, in trial order. Across the two bases this covers 371,712 amplitudes from 67 and 74 trials respectively. All 18 final energies match exactly. Maximum absolute deviation from the saved independent PySCF full-CI energies in the corresponding finite basis is 2.96 × 10⁻¹² and 2.47 × 10⁻¹² hartree respectively. The independent FCI solve was measured earlier. Its accuracy relative to the complete basis is a separate question.

Use the [trial environment](trial-sweep.md#verification-and-replay) and run from the repository root.

```sh
bench=docs/benchmarks/chemistry-readout/trial_sweep.py
python "$bench" build /tmp/h2-trial-workers
python "$bench" /tmp/h2-trial-workers rebuild:1 1 rebuild:3 3 rebuild:5 5 rebuild:9 9 9 rebuild:9 5 rebuild:5 3 rebuild:3 1 rebuild:1
```
