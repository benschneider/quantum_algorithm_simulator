# Reusing trial circuits across the H₂ stretch

The [workspace and CPU load comparison](workspace-sweep.md) measures the current driver. For replay of the layout-only runs below, replace bare worker counts N with `cached:N`.

The [earlier matched layout and worker comparison](layout-loads.md) includes the bounded integral workspace and three-worker measurements.

The [worker memory profile](operator-layout.md) measures the subsequent change to the Python integral layout. Set `H2_INTEGRALS=original` to reproduce the integral handling used in the measurements below.

The [two-column separability check](../dense-crossover/split-minors.md#h₂-stretch) measures the subsequent execution improvement with layout reuse in both builds.

December 4, 2026. At each of nine geometries (0.50–2.85 Å), the restricted Hartree–Fock determinant starts a projected Davidson solve. PySCF supplies the molecular integrals. Each trial places both electrons in the full alpha/beta configuration space, with 784 or 3,600 real coefficients padded to 10 or 12 qubits. The public Quantsim amplitude result supplies the next residual and the final normalized energy. The stopping rule is ‖Hψ − Eψ‖ < 3 × 10⁻⁶ Eh. [Driver](trial_sweep.py) · [Native worker](trial_worker.rs)

## Layout and worker recheck after grouped memory recovery

December 5, 2026. Same nine distances and matched rebuild / reuse protocol as below. The [grouped memory change](../dense-crossover/budget-boundary.md) targets circuits with explicit limits. H₂ is an independent regression check using the public amplitude API. Each worker holds its own Ry/CX plan, takes a complete geometry from the queue and executes its successive trials in order. Both modes use one numerical thread per worker. [Raw measurements and assignments](layout-recheck.csv)

| Orbitals | Workers | Generation, summed (ms) | Launch to result (s) | Peak RSS (MiB) | Assigned with reuse |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 14.95 / 6.26 | 1.089 / 0.835 | 137 / 137 | 99.9% |
| 28 | 5 | 18.40 / 8.50 | 0.762 / 0.560 | 607 / 604 | 89.2% |
| 28 | 9 | 22.69 / 10.41 | 0.598 / 0.600 | 1,064 / 1,057 | 95.1% |
| 60 | 1 | 52.65 / 19.11 | 4.354 / 4.373 | 481 / 482 | 100.0% |
| 60 | 5 | 59.39 / 21.31 | 1.526 / 1.551 | 2,310 / 2,307 | 87.7% |
| 60 | 9 | 87.07 / 29.26 | 1.355 / 1.299 | 4,141 / 4,129 | 94.6% |

Times are means from two runs in opposite orders. Peak is the larger sampled sum of process RSS. Assigned measures time holding a geometry as a fraction of available worker time after startup, including waits. Generation fell by 54–66% across the configurations. On the 60-orbital single-worker sweep, its share of total time fell from 1.21% to 0.44%. The time saved is small relative to variation in the full sweep. Five workers handled the nine geometries with 1,822 MiB less peak RSS than nine at 60 orbitals, finishing 0.252 s later. At 28 orbitals five workers gave the lowest mean full time in this comparison. A preferred worker count depends on batch size, available memory and startup cost.

Each mode and worker count reproduced all 371,712 complex amplitudes by digest across 141 trials and all 18 final energies exactly against the saved reference. The independent PySCF full-CI values are the saved measurements. To repeat after building the workers, pass `rebuild:1 1 rebuild:5 5 rebuild:9 9 9 rebuild:9 5 rebuild:5 1 rebuild:1` to the driver after the worker directory.

## Isolating the layout cost

December 5, 2026. This comparison keeps the current Rust engine, angle transform, persistent worker, binary frames and geometry queue identical. The rebuild mode drops the plan and constructs it from the incoming angles on each trial. The reuse mode prepares the layout once per worker at startup and updates its angles in place. Both execute every gate from the zero state. The earlier Python comparison below also includes changes in synthesis, transfer and process startup.

Cells give rebuild / reuse. Generation includes Python branch calculation, binary frame preparation and native binding, summed across trials and workers. Ready wall time starts after worker initialization. Full wall time includes initialization and ends at the last result. Times are means of two runs in opposite orders. Memory is the larger process-tree RSS sample from those runs, sampled every 10 ms and subject to shared-page double counting. Apple M1 Max, release build. [Paired samples](layout-reuse.csv)

| Orbitals | Workers | Generation (ms) | Ready (s) | Full sweep (s) | Peak (MiB) |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 15.04 / 6.35 | 0.500 / 0.481 | 1.012 / 0.861 | 137 / 137 |
| 28 | 4 | 18.22 / 8.21 | 0.196 / 0.191 | 0.631 / 0.625 | 485 / 489 |
| 28 | 9 | 22.84 / 10.09 | 0.105 / 0.105 | 0.602 / 0.603 | 1061 / 1055 |
| 60 | 1 | 52.91 / 18.97 | 4.393 / 4.415 | 4.774 / 4.796 | 481 / 480 |
| 60 | 4 | 57.33 / 20.59 | 1.582 / 1.581 | 2.019 / 2.014 | 1853 / 1853 |
| 60 | 9 | 72.14 / 27.54 | 1.429 / 0.825 | 1.935 / 1.328 | 4132 / 4129 |

Reuse cuts generation time by 55–64% across these configurations. Generation accounted for about 1% of the single-worker 60-orbital sweep before reuse. Full wall time varies more than the saved generation time. In particular the two nine-worker rebuilds for 60 orbitals took 1.373 and 2.497 s, with identical trial assignments. Both are included. The difference between the means cannot be attributed to layout reuse alone.

### How evenly do the workers share nine geometries?

A separate sweep measures time from dispatch to receipt for each job. The assigned fraction divides the total time workers held a geometry by the available worker time after initialization. It includes waits on subprocesses and scheduling. CPU utilization would require a separate measurement. The queue assigns whole geometries because each trial depends on the preceding residual. Each worker keeps one plan and limits its numerical libraries to one thread. [Assignments and samples](layout-loads.csv)

| Workers | 28 full (s) | Peak (MiB) | Assigned | 60 full (s) | Peak (MiB) | Assigned |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0.633 | 371 | 96.4% | 2.111 | 1393 | 97.9% |
| 4 | 0.632 | 484 | 79.8% | 1.990 | 1850 | 82.3% |
| 5 | 0.568 | 608 | 89.3% | 1.659 | 2312 | 88.6% |
| 8 | 0.593 | 942 | 69.8% | 1.623 | 3669 | 69.8% |
| 9 | 0.607 | 1060 | 94.4% | 1.343 | 4127 | 94.4% |

Three workers each handle three geometries and keep memory low. With eight workers, one worker has to finish a second geometry while the others become idle. For 60 orbitals, five workers finished within 36 ms of eight using 1,357 MiB less peak RSS. Nine workers each took one geometry and gave the lowest wall time at that basis. These choices depend on batch size and available memory. The driver leaves worker count explicit.

Both sweeps checked all 371,712 complex amplitudes by digest across 141 trials per pair of bases, including padding. Every final energy equaled the saved original for each of the 18 geometries. The independent full-CI comparison below therefore holds unchanged. Replay after building the workers as described below.

```sh
python "$bench" /tmp/h2-trial-workers rebuild:1 1 rebuild:4 4 rebuild:9 9 9 rebuild:9 4 rebuild:4 1 rebuild:1
python "$bench" /tmp/h2-trial-workers 3 4 5 8 9 9 8 5 4 3
```

## Circuit generation

These measurements describe the first version of the reusable layout. The current plan uses a Walsh transform with a rounding check and an ordered fallback. [Angle binding, proof and updated sweep](angle-updates.md)

The reusable Rust plan builds the Gray-code CX pattern and remembers the position of every Ry gate. Python supplies the conditional angles computed from the trial coefficients. The worker updates the rotations in place, executes the circuit from zero, and returns every complex amplitude. It retains the layout and readout addresses across trials and geometries of the same width. Angle synthesis uses the original ordered signed sums in f64, followed by f32 rotation parameters. The plan works for arbitrary conditional Ry angles. Its storage grows linearly in the number of coefficients and the signed sums take quadratic work. [Core plan and signed-branch test](../../../crates/quantsim_core/src/ry_preparation.rs)

| Basis | Original synthesis (s) | Cached angle updates (s) | Cached public amplitude API (s) |
|---|---:|---:|---:|
| cc-pvtz | 3.742 | 0.027 | 0.404 |
| cc-pvqz | 66.266 | 0.411 | 6.592 |

The synthesis columns include Python branch calculations. The original includes the nested Python sums and text generation. The cached column includes frame construction and native angle binding. Worker persistence, binary transfer and native summation all contribute to the end-to-end change. Layout construction is included in launch-to-result time.

## Worker scaling

The latest [normalization comparison](../dense-crossover/ordered-mass.md#molecular-sweep) measures execution after angle binding, with the same reusable layout in both builds.

A subsequent change to grouped gate execution reduced the cost of the public amplitude calls. The paired comparison uses this cached layout for both builds. [Grouped pair updates and timings](../dense-crossover/small-factors.md)

Each geometry worker has a Python solver and a Rust circuit process. A shared queue starts stretched geometries first and assigns another complete geometry to the next available worker. The dependency between successive trials stays local. BLAS, OpenMP, Accelerate and Rayon use one thread per worker. The raw CSV reports the trial count per worker. Nine geometries cap the available concurrency at nine. [Raw trials](trial-timings.csv)

| Plan / workers | 28 ready (s) | 28 launch (s) | 28 peak (MiB) | 60 ready (s) | 60 launch (s) | 60 peak (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| Original / 1 | 5.240 | 5.674 | 142 | 76.439 | 76.854 | 482 |
| Cached / 1 | 0.801 | 1.448 | 143 | 9.710 | 10.131 | 482 |
| Cached / 2 | 0.460 | 0.886 | 264 | 5.381 | 5.806 | 940 |
| Cached / 4 | 0.285 | 0.719 | 494 | 3.306 | 3.747 | 1856 |
| Cached / 8 | 0.210 | 0.693 | 940 | 2.306 | 2.796 | 3674 |
| Cached / 9 | 0.143 | 0.687 | 1056 | 1.601 | 2.151 | 4129 |

Wall times cover all nine geometries. Ready time begins when all workers have loaded their dependencies and plans. Launch time starts before spawning workers. Both end at receipt of the last result and include integrals, optimizer steps and amplitude hashing. Peaks are the largest concurrent sum of controller, solver and native worker RSS sampled every 10 ms. Shared pages can be counted several times and brief peaks may fall between samples. Timings average two cached runs in opposite worker-count order, with a matched original run between them. Peak memory is the maximum of both samples. Compilation and independent FCI verification are outside the timers. macOS arm64, 10 logical CPUs, Python 3.13.2, NumPy 2.3.5, SciPy 1.15.2, PySCF 2.10.0, psutil 7.0.0.

## Verification and replay

All 67 trials in cc-pVTZ and 74 in cc-pVQZ matched the original sequence at every worker count. SHA-256 covered every byte of every complex128 output, including padding before normalization (371,712 amplitudes across both bases). Each geometry reached the identical final energy. The largest differences from the independently measured PySCF full-CI energies were 2.96 × 10⁻¹² Eh and 2.47 × 10⁻¹² Eh respectively. The original measurements and FCI energies are stored per geometry. [Reference digests and energies](trial-reference.csv)

Run from the repository root in the chemistry benchmark environment. The first command builds both workers from the same Rust checkout. Running `original` first establishes local reference digests for environments with different numerical libraries. Cached-only runs check the saved digests. Every mode checks the saved full-CI energies.

```sh
bench=docs/benchmarks/chemistry-readout/trial_sweep.py
python "$bench" build /tmp/h2-trial-workers
python "$bench" /tmp/h2-trial-workers original 1 2 4 8 9
```
