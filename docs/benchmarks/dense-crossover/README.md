# Dense versus grouped across the editor width boundary

Native release builds on an Apple M1 Max. The Rust core matches source commit `0cb28c8` with local 0.4.4 packaging metadata. Each row in [the raw trials](trials.csv) is one fresh process with one Rayon thread. [Medians](medians.csv) summarize three processes per cell. Routes run sequentially, rotating their order. Compare within a width and depth. Each width has its own reproducible circuit, so differences between widths also reflect the pairings.

## Results

Each route cell gives **evolution ms / readout ms / peak RSS MiB**. The group column reports wires. Each statistic is the median of its own three measurements.

| Qubits | Rounds | Gates | Largest grouped factor | Auto | Dense | Grouped |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 1 | 30 | 2 | 161.6 / 3.25 / 14.3 | 161.5 / 3.31 / 14.3 | 0.021 / 0.013 / 2.2 |
| 20 | 2 | 60 | 14 | 331.3 / 3.34 / 14.4 | 331.1 / 3.29 / 14.4 | 0.683 / 0.073 / 2.6 |
| 20 | 4 | 120 | 20 | 658.0 / 3.54 / 14.5 | 658.0 / 3.52 / 14.5 | 410.2 / 5.91 / 22.6 |
| 20 | 8 | 240 | 20 | 1,304.8 / 3.42 / 14.6 | 1,304.6 / 3.40 / 14.6 | 1,465.0 / 5.92 / 22.7 |
| 21 | 1 | 31 | 2 | 328.9 / 6.59 / 26.3 | 328.2 / 6.60 / 26.3 | 0.021 / 0.014 / 2.3 |
| 21 | 2 | 62 | 13 | 690.2 / 6.69 / 26.4 | 688.9 / 6.54 / 26.4 | 0.243 / 0.028 / 2.4 |
| 21 | 4 | 124 | 21 | 1,362.2 / 6.77 / 26.5 | 1,362.1 / 6.52 / 26.5 | 725.6 / 11.81 / 34.5 |
| 21 | 8 | 248 | 21 | 2,685.4 / 6.57 / 26.6 | 2,681.8 / 6.94 / 26.6 | 2,874.0 / 11.81 / 34.6 |
| 22 | 1 | 33 | 2 | 0.026 / 0.015 / 2.3 | 716.9 / 13.17 / 50.3 | 0.026 / 0.015 / 2.3 |
| 22 | 2 | 66 | 8 | 0.055 / 0.012 / 2.3 | 1,593.0 / 13.07 / 50.4 | 0.050 / 0.013 / 2.3 |
| 22 | 4 | 132 | 22 | 1,791.9 / 23.61 / 82.6 | 3,057.5 / 13.08 / 50.5 | 1,791.0 / 23.64 / 82.6 |
| 22 | 8 | 264 | 22 | 6,447.9 / 23.61 / 82.7 | 5,897.9 / 13.02 / 50.6 | 6,441.4 / 23.62 / 82.7 |
| 24 | 1 | 36 | 2 | 0.028 / 0.016 / 2.3 | 3,102.1 / 52.22 / 194.4 | 0.023 / 0.016 / 2.3 |
| 24 | 2 | 72 | 22 | 167.2 / 23.64 / 70.5 | 6,512.0 / 52.15 / 194.4 | 166.8 / 23.71 / 70.4 |
| 24 | 4 | 144 | 24 | 8,756.4 / 94.68 / 326.5 | 13,154.7 / 52.31 / 194.5 | 8,730.8 / 94.84 / 326.5 |
| 24 | 8 | 288 | 24 | 29,081.6 / 94.64 / 326.5 | 25,571.3 / 51.97 / 194.6 | 29,084.1 / 94.72 / 326.5 |

At every width the grouped route had lower total runtime at four rounds, and dense had lower total runtime at eight. The largest factor covered the whole register at both depths. At 24 qubits dense saved 3.55 s and about 132 MiB at eight rounds. The editor chose grouped there. At 21 qubits and two rounds the editor chose dense (697 ms), while grouped needed 0.270 ms for the same queries. This sweep uses one pairing seed per width and a partial readout. It does not establish a portable switching point, the cost of a mid-circuit conversion, or the cost of delivering every basis probability to the UI.

## Circuit and timing

- A round has two columns. The first applies an independent signed, non-Clifford Rx or Ry to each wire, using an angle drawn from 0.65–2.45 radians in magnitude. The second applies disjoint CX gates with randomized orientations. Each pair spans at least one quarter of the register width rounded down. One wire sits out of the pairing at odd widths. All wires start in zero. Depths 1, 2, 4, and 8 are nested prefixes of the same circuit at each width.
- **Auto** mirrors the editor’s width decision and calls the production runner: dense at 20–21 and automatic compact execution at 22–24. Both wide circuits return a grouped state at every measured depth. No GUI painting, sampling, or snapshot copies are included.
- **Evolution** starts after circuit construction, includes validation, planning where applicable, and state preparation. Dense evolution ends before the mandatory final probability-vector pass. A timestamp around that pass in a temporary copy of the core assigns its cost to readout. The runner applies every gate normally.
- **Readout** requests the same 256 complex amplitudes, including both endpoint indices, and three single-wire probabilities (first, middle, last). Dense readout includes constructing the probability vector and summing the three marginals. Grouped readout uses the public factor-aware queries. Total time is measured per process before computing medians.
- **Peak RSS** covers the entire worker process, including input construction, the retained state, workspaces, and readout. Group width is the largest actual factor returned by grouped execution at that checkpoint. Dense retains one full-register vector; it does not track factor sizes. Group width alone does not describe the work before the checkpoint.

## Verification and replay

The independent reference uses Qulacs 0.6.14 in complex128, the same serialized angles rounded to f32, and its opposite rotation-angle convention. At 20 and 21 wires it checks every complex amplitude of every route at each depth, with no global-phase alignment. These extra vector exports run outside the timed/RSS trials. At 22 and 24 wires the check compares the 256 amplitude probes and all three marginals across methods. [Accuracy results](accuracy.csv) distinguish full-vector errors from sampled cross-checks.

Across the independent 20- and 21-qubit full-vector checks, the largest absolute amplitude errors were 8.25e-6 for dense and 2.58e-9 for grouped. The largest dense vector L2 error was 8.04e-4. At 22 and 24 qubits, auto and grouped produced identical readouts in this probe. The largest cross-route discrepancies with dense were 4.72e-6 for an amplitude and 2.96e-5 for a marginal.

For a numerical control, a second temporary core build changed only `MIN_SUBSPACE_PROBABILITY` from `1e-12` to zero in `src/core/engine.rs` relative to the timing build. Replaying the same dense worker and Qulacs reference at 21 qubits reduced the two-round maximum amplitude error from 8.25e-6 to 4.15e-9. At eight rounds the full-vector L2 error fell from 8.04e-4 to 4.97e-7. All timing results above use the pre-fix threshold. [Control results](pruning-control.csv)

After removing magnitude pruning in both dense gate kernels, the eight 20- and 21-qubit production runs had a worst absolute amplitude error of 6.70e-9 and a worst vector L2 error of 4.97e-7 against the same Qulacs reference. The comparison used all 12,582,912 amplitudes across the eight final vectors. [Post-fix dense accuracy](dense-fix.csv)

From the repository root, use a Python environment with NumPy and Qulacs for the second command. Cargo builds offline and needs the dependencies from the core lockfile in its cache.

```sh
python3 docs/benchmarks/dense-crossover/run.py
target/qulacs-venv/bin/python docs/benchmarks/dense-crossover/check.py
python3 docs/benchmarks/dense-crossover/summarize.py
```

## Dense editor step timing

The production editor handled timestep selections 4, 16, then 4 on the same seeded circuit. Each measurement includes evolution from the initial state, final probabilities, state validation and preparation of the editor readouts. Window painting is outside the timer. The baseline includes the accuracy fix above. The optimized kernel loads all four coefficients of a fully populated one-qubit gate once before processing amplitude pairs.

| Qubits | Rounds | Dense before (ms) | Dense after (ms) | Forced grouped (ms) |
|---:|---:|---:|---:|---:|
| 20 | 2 | 333.6 | 293.1 | 51.5 |
| 20 | 8 | 1,296.6 | 1,143.7 | 1,621.2 |
| 21 | 2 | 686.8 | 599.3 | 102.2 |
| 21 | 8 | 2,631.7 | 2,299.6 | 3,211.4 |

Each cell is a median across three native release processes per route with one Rayon thread. Each process visited two rounds twice and eight rounds once. The route order rotated between trials. The grouped comparison used a temporary editor build that evolved the selected prefix with the grouped runner, expanded every amplitude to complex f32, computed its probability and passed the vectors through the same validation and readout code. Full-vector hashes over the real and imaginary f32 bit patterns matched between both dense builds at every visit. The grouped route is experimental. This sweep covers one circuit seed per width. [Individual step timings](editor-step.csv)

## Native editor route selection

For native 20–21-qubit prefixes containing built-in Rx, Ry and CX, the editor estimates grouped work from wire connectivity. Each wire starts alone. Each CX joins its two wire groups. For each gate the estimate counts two to the power of the resulting group width. Before the dense kernel changes below, the editor chose grouped when the sum was below 40% of the dense estimate (gate count times full vector length), there are at least as many gates as wires, and the input uses a product preparation. Group sizes here are upper bounds because actual gates can leave wires separable. Both routes produce the full editor state and all its readouts.

The sweep used the seeded long-range circuit generator above with base seeds 53, 103 and 197 (plus the register width). Selections visited two, four, six, then eight rounds in one editor instance. At each width and seed we timed one native release run per route with one Rayon thread, including readout preparation and excluding painting and accuracy exports. The 40% cutoff was chosen on seed 53 and predicted the quicker forced route at all 16 checkpoints on the two additional seeds. This is a single-machine comparison. The closest held-out result was 949 ms grouped versus 991 ms dense. Each automatic state was compared in full against Qulacs complex128 using the same f32 input angles and no global-phase alignment. The largest absolute amplitude error across 37,748,736 entries was 3.17e-9. [Per-seed timings, cost estimates and errors](editor-selector.csv)

## Dense CX and rotation kernels

On the 21-qubit, eight-round workload (168 rotations and 80 CX gates), the native editor dropped from 2,285 ms to 762 ms. Qulacs 0.6.14 with the same editor readout took 795 ms in the matched run. These are medians of nine single-threaded release measurements per implementation: three trials on each of seeds 53, 103 and 197, with the implementation order rotated. Each trial evolved the entire prefix from zero. The timers included final probabilities, state validation and editor readout preparation. Circuit authoring, painting, and verification exports were outside the timers. Qulacs timings included exporting its complex128 vector and converting it to the editor's complex64 representation. [Per-trial timings and errors](dense-21-eight-rounds.csv)

A separate gate-by-gate replay on seed 53 measured 1,591 ms in CX before and 169 ms after recognizing its prepared permutation matrix. Rotations went from 657 ms to 553 ms using the real or purely imaginary parts of their coefficients directly. The editor still validates and prepares the same full readout. Every before/after amplitude matched byte for byte on all three eight-round circuits, with maximum absolute error 1.96e-9 against the independent Qulacs vectors. The dense runner also reproduced all 1,024 shots per circuit in order with RNG seed 314159.

The optimized dense path moved the native grouped selection cutoff to 1/16 (6.25%) of estimated dense work. Forced-route checks at two, three, four and eight rounds on the same three seeds and two widths agreed with the new selection at 23 of 24 checkpoints. At 20 qubits, seed 103 and two rounds, grouped took 110 ms and dense took 102 ms. Those crossover measurements are one run per route per checkpoint. [Crossover and full-vector accuracy](dense-kernel-crossover.csv)
