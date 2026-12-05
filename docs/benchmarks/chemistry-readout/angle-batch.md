# Reusing Ry/CX layouts across independent angle frames

The [packed real norm comparison](../dense-crossover/real-zeros.md) measures deferred zero-sign restoration on general circuits, recorded H₂ frames and the live optimizer. Apply its baseline patch first to replay the earlier engine comparison.

December 5, 2026, Apple M1 Max. [RyPreparation::evaluate_batch](../../../crates/quantsim_core/src/ry_preparation.rs) accepts independent frames of branch angles. It shares the [bounded queue](../dense-crossover/bounded-batch.md) with ordinary circuit evaluations. Each lane builds a layout on its first valid frame and updates the Ry parameters on subsequent frames of the same width. The CX gates, Ry positions and transform scratch are retained until the lane changes width or the batch returns. Each evaluation starts with a fresh state. An invalid input gets its own error and skips the readout. A callback can use any solver and return an owned state or readout. Results follow input order. The cap limits active callbacks and layouts per invocation, with separate memory for inputs, outputs and simulation. WebAssembly processes the frames sequentially. A single persistent RyPreparation remains appropriate when inputs arrive one at a time.

## Recorded H₂ trials

The [capture](replay_angles.py) runs the live optimizer in distance order using its existing persistent native worker, verifies every trial against the [saved reference](trial-reference.csv), and records the angle frames and corresponding raw complex outputs in temporary files. There are 67 trials at 28 orbitals (10 wires, 1,023 angles per frame) and 74 at 60 orbitals (12 wires, 4,095 angles). The [batch worker](angle_batch.rs) can evaluate those recorded frames independently. In a live optimization each next frame depends on the previous state. The [live sweep](workspace-loads.md) uses independent geometries for parallelism. The replay measures simulator throughput for inputs that are already available, including a possible independent parameter sweep.

Both modes use the same eight-thread native pool and scheduling cap. Rebuild constructs a fresh plan in every callback. Reuse constructs at most one plan per lane per batch of equal-width frames. Binding measures the whole batch including dispatch, layout construction, angle updates and teardown. Full additionally executes the public amplitude API over all padded addresses, dropping the result inside the callback. Inputs and pool are ready before timing. Each measurement builds layouts afresh at the start of the batch, including on repeats. The timer excludes file I/O, Python angle generation, optimizer steps, integrals and energy evaluation. The verification run exports every value separately.

Cells give rebuild → reuse for a complete batch of 67 or 74 frames. The [measurements](angle-batch.csv) use three timed rounds with case and mode order shuffled using seed 311, one warmup per process and five timed batches for binding or two for full simulation. Times are medians. Peak is the maximum simulator process RSS over the three full simulation rounds, including input frames. Cores used is median process CPU time divided by wall time for full simulation with reuse. The peak excludes Python, which runs separately to record and replay the frames. These numbers have a different scope from the aggregate process RSS in the live chemistry sweep.

| Orbitals | Active cap | Binding (ms) | Binding and simulation (ms) | Full peak (MiB) | Cores used |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 8.34 → 0.62 | 89.96 → 81.89 | 5.81 → 5.70 | 1.00 |
| 28 | 2 | 6.69 → 0.51 | 54.35 → 50.18 | 6.81 → 6.72 | 2.00 |
| 28 | 4 | 3.41 → 0.43 | 26.59 → 24.76 | 8.36 → 8.36 | 3.92 |
| 28 | 8 | 3.19 → 0.54 | 16.02 → 14.79 | 11.94 → 11.19 | 7.62 |
| 60 | 1 | 36.07 → 2.97 | 764.71 → 731.96 | 10.69 → 10.50 | 1.00 |
| 60 | 2 | 27.27 → 2.23 | 417.06 → 402.19 | 12.88 → 12.47 | 1.98 |
| 60 | 4 | 11.27 → 1.87 | 216.26 → 207.71 | 16.25 → 16.69 | 3.89 |
| 60 | 8 | 9.15 → 1.91 | 115.33 → 111.03 | 25.81 → 23.89 | 7.43 |

Single-lane binding improved by about 13.5× and 12.1× respectively. Full single-lane elapsed time fell by 9.0% and 4.3%. At eight active lanes the gains over rebuilding were 7.7% and 3.7% for full simulation. Full throughput with reuse scaled by 5.54× and 6.59× from one to eight lanes, with greater memory consumption as more layouts and states were active. Binding alone had its shortest median on four lanes for both widths. It is a small fraction of the full simulation. These controls cover one CPU and two homogeneous frame sizes. There is no automatic concurrency threshold.

## Agreement and replay

All 371,571 bound f32 parameters and 371,712 complex amplitudes matched by digest between rebuilding and reuse at all four caps. Full amplitude exports matched the captured reference bytes, including padding and signed zeros. The eight-lane results were fed back through the optimizer in their original order. It requested exactly the recorded frame bytes at every step, consumed the entire sequence and produced [the same 18 energies and trial digests](angle-batch-energies.csv). This verifies feedback compatibility within the existing finite orbital bases. The [shot check](angle_batch_shots.rs) separately compared the complete grouped sampling sequences against fresh layouts on a one-thread pool. All 108,288 ordered shots matched at each cap (256 shots for each of three seeds per trial).

The native release suite passed 439 library and integration tests. The new tests cover bounded workspace creation and reuse, mixed widths, empty and invalid frames, nonfinite and out-of-range angles, signed amplitudes, error isolation and indexed seeds. Both batch documentation examples passed. The [portable check](../dense-crossover/bounded-batch.md#verification-and-replay) verified 28 circuit results and 24 angle-frame results under Node. Clippy completed with 18 existing warnings.

Use the [chemistry environment](workspace-sweep.md#checks-and-replay) and a fresh scratch directory for the captured files. The scripts refuse to overwrite existing frames or batch outputs.

```sh
h=docs/benchmarks/chemistry-readout
d=$(mktemp -d)
python "$h/trial_sweep.py" build "$d/trial"
H2_INTEGRALS=bounded python "$h/replay_angles.py" "$d" "$d/trial/worker" > "$d/reference.csv"
python "$h/compare_angle_batch.py" build "$d/batch"
python "$h/compare_angle_batch.py" "$d/batch/worker" "$d" > "$d/results.csv"
H2_INTEGRALS=bounded python "$h/replay_angles.py" "$d" > "$d/replay.csv"
cmp "$d/reference.csv" "$d/replay.csv"
python "$h/compare_angle_batch.py" build-shots "$d/shots"
"$d/shots/worker" "$d"
```
