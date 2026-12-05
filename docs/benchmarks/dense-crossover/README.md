# Dense versus grouped across the editor width boundary

The [packed real norm comparison](real-zeros.md) measures deferred zero-sign restoration on general circuits, recorded H₂ frames and the live optimizer. Apply its baseline patch first to replay the earlier engine comparison.

The [bounded batch interface](bounded-batch.md) measures automatic solver selection and immediate readout on equal and uneven batches with one shared pool.

The [batch scheduling comparison](batch-workers.md) rechecks the 16-wire timing and measures how eight workers can share independent evolutions.

The [earlier parallel pair comparison](early-pool.md) tests worker scheduling at 15 wires and rechecks H₂ trial generation. Apply its baseline patch first to replay the previous comparison.

The [paired matrix comparison](pair-zeros.md) measures when gate outputs already have the required zero signs. It covers each width from 8 to 16 and includes larger controls. Apply its baseline patch first to replay the preceding comparison.

The [wide real norm comparison](real-segments.md) extends the two-lane sum to larger factors and measures threaded evolution across three seeds at 20 and 22 wires. Apply its baseline patch first to replay the preceding comparison.

The [packed real norm comparison](real-mass.md) measures repeated Ry/CX trials and checks transfer to randomly mixed circuits. Apply its baseline patch first to replay the preceding comparisons.

The [consecutive split comparison](projected-coverage.md) measures reuse of occupied blocks after detaching a wire. Apply its baseline patch first to replay the full transfer comparison.

The [full transfer comparison](compact-halves.md) measures parallel compaction when the sparse mask is unavailable. Apply its baseline patch first to replay the preceding results.

The [bounded transfer comparison](compact-blocks.md) measures skipping unchanged blocks during in-place compaction. Apply its baseline patch before replaying the preceding results.

The [split and join comparison](split-workers.md) investigates the four-worker repeated-split slowdown. Apply its baseline patch first to replay the preceding results.

The [direct product comparison](direct-rows.md) measures writing joined amplitudes directly into reserved storage. Apply its baseline patch first to replay the preceding results.

The [group growth comparison](group-growth.md) measures the subsequent change to native allocation during large joins. Apply its baseline patch before replaying earlier comparisons.

The [fixed-pool comparison](task-size.md) measures the subsequent change to normalization tile sizes. Reverse that change first for replay of the earlier benchmarks.

The [threaded comparison](wide-real.md) extends packed real updates across the 16-wire boundary and measures their worker crossover. Reverse that change first when replaying the earlier experiments.

The [contiguous real amplitude comparison](real-runs.md) measures the subsequent native grouped update on H₂ and mixed circuits.

The [ordered prefix comparison](tensor-prefix.md) measures the subsequent improvement to tensor products in fresh and retained storage.

The [rejoin comparison](rejoin-capacity.md) covers reusing capacity after a budget-limited split.

The [tensor transfer comparison](tensor-transfer.md) measures subsequent improvements to joining factors and moving amplitudes after a successful split.

The [occupied region comparison](occupied-regions.md) covers the subsequent optimization for sparse factors when the two-column check is inconclusive.

[Two-column separability check](split-minors.md) covers the subsequent grouped solver change and its sparse controls.

The 2–16 qubit sweep measures the grouped solver's pair updates on mixed circuits and H₂ trial states. [Small factors](small-factors.md)

The follow-up profiles separability checks and tests the pivot search through 20 qubits. [Pivot search](pivot-search.md)

The next profile tests sharing the rounding check for ordered normalization across small and large factors, including WebAssembly and the H₂ sweep. [Ordered normalization](ordered-mass.md)

The grouped solver can also recognize independent pairs from the nonzero entries of a registry matrix. [Matrix recognition and worker comparison](matrix-pairs.md) · [Division on load](matrix-division.md)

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

## Mixed rotations and controlled gates at 21 qubits

Starting at the first gate in each family, replace every fourth rotation with Rz and every fourth CX with CZ. Apply each change separately and together. All variants reuse the eight-round fixtures' original wire pairs, orientations, angles and gate order. Each has 248 gates on 21 qubits. Base seeds are 53, 103 and 197. The local checkpoint is `d823ff9`.

| Gate replacements | Quantsim auto (ms) | Forced dense (ms) | Qulacs (ms) |
|---|---:|---:|---:|
| Original control | 661 | 659 | 684 |
| 42 rotations to Rz | 694 | 698 | 631 |
| 20 CX to CZ | 967 | 966 | 681 |
| Both | 1,002 | 998 | 635 |

Medians cover three trials per seed. Run order rotates within each seed. Each single-threaded release run starts from zero and produces the full editor readout. Qulacs 0.6.14 includes vector export, conversion and the same Rust readout preparation. Fixture construction, painting and accuracy checks are outside the timers. Auto chose dense on all variants. A forced grouped check of the combined variant took a median 2,636 ms (one run per seed). Auto and forced dense matched byte for byte on every final vector. The largest absolute amplitude difference between auto and Qulacs was 2.16e-9 without phase alignment. [Per-trial results](mixed-gate-trials.csv)

Separate gate-by-gate profiles replayed the original and combined variants once per seed. CX uses direct swaps while CZ falls through to the generic sparse matrix multiply. Replacing 20 CX with CZ alone added 306 ms to the median auto time. [Per-family profiles](mixed-gate-profile.csv)

## Dense diagonal gate kernels

The prepared CZ matrix now takes a direct sign-change path. A one-wire matrix with one diagonal entry per row, including Rz, multiplies each member of an amplitude pair by its own coefficient. Both paths retain the existing signed-zero and nonfinite handling.

| 21 qubits, eight rounds | Checkpoint (ms) | CZ path alone (ms) | CZ and diagonal one-wire paths (ms) | Qulacs (ms) |
|---|---:|---:|---:|---:|
| Original Rx/Ry/CX | 658 | 661 | 659 | 690 |
| Replace 42 rotations with Rz | 753 | 753 | 700 | 692 |
| Replace 20 CX with CZ | 1,091 | 648 | 645 | 734 |
| Both replacements | 1,107 | 742 | 683 | 697 |

The table shows the follow-up pass (trial 3), one single-threaded editor run per seed and implementation, taking the median over seeds. It includes evolution and full readout preparation with the same timing boundaries as the preceding comparison. In the initial nine measurements per variant (trials 0–2), elapsed times varied widely, including on the original control. The median paired runtime reduction for the combined circuit was 33% in that series and 38% in the follow-up. All trials are retained. [Individual measurements](diagonal-kernel-trials.csv)

## Native dense thread scaling

On the 21-wire, 248-gate Rx/Ry/CX fixture (base seed 53), both builds use Rayon. The per-gate build parallelizes one gate at a time. The updated build also processes consecutive low-wire rotations on each worker's block of amplitudes. The timing covers the Rust dense runner through final probabilities. Each cell gives the median of five fresh release processes on an Apple M1 Max. All 2,097,152 amplitudes matched bit for bit between versions and across thread counts. [Individual trials](native-thread-trials.csv)

| Threads | Per-gate Rayon (ms) | Updated kernels (ms) |
|---:|---:|---:|
| 1 | 749.7 | 605.2 |
| 2 | 367.7 | 293.0 |
| 4 | 195.9 | 155.3 |
| 8 | 129.2 | 102.3 |

Eight-thread Aer 0.18.4 took 158.1 ms on the same fixture using single precision, fusion enabled, statevector export and probability calculation. A second 20-wire fixture (base seed 197, rotation order shuffled within each timestep) took 77.5 ms before and 64.2 ms after at eight threads. Both Rust builds produced the same full-state hash on this fixture as well.

For generic two-wire sparse matrices, a target near the top of the register can leave too few contiguous blocks to occupy the worker pool. The updated kernel divides the independent amplitude quartets among workers. A separate 20-wire gate-only timing applied 32 controlled phases of 0.37 radians to the uniform state, cycling through wire pairs (0,19), (18,19), (7,18), (17,18), (12,19), (14,17), (3,19), and (16,19). Eight-thread time fell from 190.5 ms to 12.6 ms with matching full-state hashes. The one-thread medians were 239.7 ms and 239.3 ms.

Run the main fixture with `python3 docs/benchmarks/dense-crossover/thread_scaling.py`. Add `--aer` in a Python environment with Qiskit Aer and NumPy, or `--baseline-worker PATH` to compare an earlier copy of the release worker.

Gate-by-gate replay of the combined circuit measured a median of 436 ms before and 26 ms after for its 20 CZ operations, and 195 ms before and 119 ms after for its 42 Rz operations. Whole-editor timings and gate profiles were collected separately. Every final amplitude matched the checkpoint byte for byte on all twelve distinct inputs, and the largest absolute discrepancy against Qulacs was 2.16e-9. All 1,024 ordered shots per input matched with RNG seed 314159. [Gate profiles](diagonal-kernel-profile.csv)

## Native grouped updates at 22 qubits

The baseline is the released `v0.4.4` (`cea5012`). These December 2, 2026 measurements used an Apple M1 Max with 32 GiB, native release builds, and five fresh processes per cell. Before/after order alternated. The editor timings cover its Run action, including readout preparation, and exclude drawing and input construction. The MPS control measures automatic selection, evolution and three X expectations using the [phase-chain worker](../random-local-wide.rs). Peak RSS is the whole-process high-water mark. [Individual trials](native-grouped-trials.csv)

| Circuit | Wires | Gates | Threads | Before | After | Peak RSS before / after |
|---|---:|---:|---:|---:|---:|---:|
| Long-range Rx/Ry/CX, eight rounds | 22 | 264 | 8 | 5,509 ms | 1,207 ms | 88.52 / 89.28 MiB |
| Long-range Rx/Ry/CX, eight rounds | 21 | 248 | 8 | 104.57 ms | 104.03 ms | 50.92 / 50.97 MiB |
| Fixed disjoint pairs, eight rounds | 22 | 264 | 8 | 0.349 ms | 0.369 ms | 8.19 / 8.23 MiB |
| Local phase chain, automatic MPS | 2,048 | 6,143 | 1 | 2.613 ms | 2.556 ms | 4.31 / 4.28 MiB |

The 22-wire long-range circuit uses the [seeded crossover generator](run.py) with base seed 53. The fixed-pair control uses the same rotations and replaces each CX layer with pairs `(j, j + 11)` for `j = 0..10`. Both run all 16 authored columns. The MPS control retained bond two and returned the same three expectations.

For the 22-wire long-range circuit, the prior and updated grouped runners produced byte-identical real and imaginary f64 components for all 4,194,304 amplitudes. All 22 wire probabilities, wire group orderings and 3,072 ordered shots matched (1,024 each at seeds 42, 53 and 314159). Maximum absolute complex-amplitude error against Qulacs 0.6.14 was 6.52 × 10⁻¹⁰ without phase alignment. A trial handoff to single precision changed four of those shots. The retained implementation updates the existing double-precision group in place.

In three separate instrumented runs of the updated core, median evolution took 1,058 ms. For factors of at least 16 wires, the ordered sum of squared magnitudes accounted for 707 ms, scaling the normalized amplitudes for 104 ms, the gate updates for 114 ms and checking for separable wires for 110 ms. The sum order is retained because it determines floating-point normalization at every gate.

## Exact parallel normalization

On December 2, 2026, the same native editor Run benchmark compared the preceding in-place grouped implementation with parallel normalization. Each cell is the median of five fresh release processes on the M1 Max with eight workers, alternating implementation order. All three long-range circuits have 22 wires, 264 gates and eight rounds. The seed changes both gate angles and long-range pairings. [Individual runs](grouped-normalization.csv)

| Circuit | Previous | Parallel normalization | Peak RSS before / after |
|---|---:|---:|---:|
| Long-range, seed 53 | 1,200 ms | 722 ms | 89.27 / 89.28 MiB |
| Long-range, seed 103 | 1,177 ms | 706 ms | 93.05 / 93.05 MiB |
| Long-range, seed 197 | 1,338 ms | 795 ms | 89.97 / 89.98 MiB |
| Long-range, 21 wires, seed 53 | 105.29 ms | 102.88 ms | 51.02 / 51.06 MiB |
| Fixed pairs, 22 wires, seed 53 | 0.348 ms | 0.347 ms | 8.23 / 8.22 MiB |

The running sum of squared magnitudes can only increase. Between successive powers of two, adjacent normal f64 values are equally spaced. Each 8,192-entry block computes its effect for both possible low bits of the incoming sum to preserve ties-to-even. If the actual sum falls outside the predicted exponent range or crosses its upper bound, the block is added sequentially. Zero-mass blocks contribute zero. The block method starts at 262,144 amplitudes and four native workers. In an isolated norm sweep, two workers took longer than the scalar fold on dense factors from 18 to 22 wires. With eight workers the 22-wire dense norm fell from 4.19 ms to 1.33 ms. [Implementation and rounding-boundary tests](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs)

Across the three 22-wire circuits, all 12,582,912 complex amplitudes were byte-identical to the previous implementation. The 66 wire probabilities and corresponding group orderings matched, as did all 9,216 shots in order (1,024 per circuit at each of seeds 42, 53 and 314159). The maximum absolute amplitude error across all three circuits against Qulacs 0.6.14 complex128 was 6.52 × 10⁻¹⁰ without phase alignment.

On seed 53, three instrumented core runs put the median time in the large-factor sum at 236 ms, down from 707 ms in the preceding profile. Median core evolution took 588 ms. Gate updates took 103 ms, dividing by the norm took 106 ms and checking for separable wires took 109 ms.

## Dense and grouped with the same editor readout

The 22-wire experiment timed the native editor Run action on December 2, 2026, using the same wide-editor readout for all three routes. Each route prepares all 22 marginals, 1,024 seeded shots, the frequency table and bins, the waveform, and retained amplitude lookup and factor membership. The dense experiment runs single-precision dense evolution from the start, then widens and permutes the vector into grouped readout order. Its simple planner follows CX joins in the authored prefix. Planning, conversion and readout are all timed. The experiment independently checked the predicted final wire order against the evolved grouped state for every timed 22-wire prefix.

The handoff experiment runs the existing compact planner and the double-precision grouped executor. Once the **actual** factor contains all 22 wires, it can use the single-precision dense engine in that factor's wire order for the remaining gates, then widen the result for readout. The experimental guard requires at least 22 remaining gates and a 128 MiB allowance for the live factor, dense copy and prepared gates. Drawing and correctness exports are outside the timer. Medians cover five fresh native release processes per cell on the M1 Max with eight workers and rotating route order. RSS is whole-process peak memory. [All 135 timing trials](matched-editor-routes.csv)

| Seed | Rounds | Gates | Grouped | Dense from start | Handoff | Peak MiB, grouped / dense / handoff |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 4 | 132 | 312 ms | 254 ms | 222 ms | 89 / 121 / 121 |
| 53 | 8 | 264 | 722 ms | 329 ms | 309 ms | 89 / 121 / 121 |
| 103 | 8 | 264 | 701 ms | 329 ms | 314 ms | 93 / 121 / 125 |
| 197 | 2 | 66 | 185 ms | 214 ms | 185 ms | 90 / 121 / 90 |
| 197 | 8 | 264 | 795 ms | 328 ms | 327 ms | 90 / 121 / 122 |

The full factor appeared in column 6 for seeds 53 and 103 and column 4 for seed 197. At two rounds, seed 197 finished with that full factor and too few remaining gates to switch. Fixed long-range pairs retained two-wire factors. Setting every rotation to zero on the seed-53 circuit preserved the complete CX connectivity but left only singleton factors. Connectivity alone overestimates the work in that case.

Across the three eight-round circuits, all routes retained the same wire order and waveform window. The handoff changed all 12,582,912 complex amplitudes at the bit level and 7 of 9,216 ordered shots. Its maximum absolute amplitude difference from grouped was 1.09 × 10⁻⁹. Dense from the start changed 4 of 9,216 shots. Both single-precision routes agreed with the Qulacs complex128 reference within 1.25 × 10⁻⁹ per amplitude on these eight-round fixtures. The top 16 displayed sample rows matched the grouped route, while some handoff histogram bins differed by one shot. The production selector keeps grouped precision for this workload. [Full-vector, readout and shot checks](matched-editor-route-checks.csv)

At 21 wires both forced routes delivered the existing full dense editor readout, including expansion of grouped amplitudes to the editor's single-precision statevector. At eight rounds on seed 53, dense took 103 ms and forced grouped took 359 ms. At two rounds, forced grouped took 95 ms and dense took 46 ms. The current 21-wire estimator selects grouped for that shallow prefix. These 21-wire timings include a different readout contract from the 22-wire rows above.

## Parallel grouped export in the native editor

For native 20–21-wire Rx/Ry/CX prefixes, the selector can evolve small groups and then expand the final amplitudes into the full editor statevector. On the 21-wire two-round circuit this last step queries 2,097,152 basis indices. The updated export distributes those queries across the existing native worker pool. Each query multiplies factors in the same order and writes its result at the same basis index. A one-worker pool uses the sequential iterator. The eligibility checks and 1/16 grouped-to-dense cost threshold are unchanged.

Medians are milliseconds for the native editor Run action, including the full readout and excluding drawing. Each cell uses five fresh M1 Max release processes with rotating route order. The previous automatic route includes the preceding grouped normalization optimization. The fixed-pair control retains the seeded rotations and uses the same disjoint CX pairs each round. [All timing and RSS trials](native-editor-grouped-export.csv)

| Wires | Circuit | Rounds | Workers | Previous auto | Updated auto | Forced dense | Peak MiB, previous / updated |
|---:|---|---:|---:|---:|---:|---:|---:|
| 21 | Long-range, seed 53 | 2 | 8 | 83.4 | 33.2 | 46.4 | 48.8 / 48.7 |
| 21 | Long-range, seed 103 | 2 | 8 | 85.3 | 33.5 | 44.3 | 50.6 / 50.6 |
| 21 | Long-range, seed 197 | 2 | 8 | 92.1 | 33.0 | 45.2 | 49.7 / 49.7 |
| 20 | Long-range, seed 53 | 2 | 8 | 39.3 | 15.7 | 22.6 | 30.9 / 30.6 |
| 21 | Fixed pairs | 8 | 8 | 98.2 | 33.6 | 102.2 | 50.2 / 50.2 |
| 21 | Long-range, seed 53 | 8 | 8 | 103.7 | 104.0 | 102.9 | 51.0 / 51.0 |
| 21 | Long-range, seed 53 | 2 | 4 | 81.4 | 40.9 | 59.1 | 48.6 / 48.4 |
| 21 | Long-range, seed 53 | 2 | 1 | 87.5 | 88.1 | 146.0 | 48.5 / 48.5 |

Across nine before/after checks, all 19,922,944 complex amplitudes and the recorded editor marginals, bins, waveform and sample-table metadata were byte-identical. The 22-wire compact control also reproduced all 3,072 ordered shots across three sampling seeds. The maximum absolute complex-amplitude difference from Qulacs 0.6.14 was 5.65 × 10⁻⁹ without phase alignment. [Per-circuit checks](native-editor-grouped-export-checks.csv)

## Fusing normalization and split-pivot selection

On December 2, 2026, the native editor ran the same 22-wire, eight-round Rx/Ry/CX circuits with eight workers on the M1 Max. The baseline was `b6b9b22`. A separate instrumented run counted pivot scans on factors of at least 65,536 amplitudes and recorded whether the preceding gate actually divided those entries by the norm. The native grouped path now scores the rounded entries as it divides them. The last index wins an exact tie. A successful split invalidates the pivot for the remainder.

| Circuit | Eligible / large scans | Share of scanned entries eligible | Editor ms, baseline → fused | Reduction | Peak RSS MiB, baseline → fused |
|---|---:|---:|---:|---:|---:|
| Long-range, 22 wires, seed 53 | 55 / 64 | 85.8% | 729.2 → 698.7 | 4.2% | 89.35 → 89.38 |
| Long-range, 22 wires, seed 103 | 51 / 66 | 75.4% | 701.8 → 679.8 | 3.1% | 93.11 → 93.15 |
| Long-range, 22 wires, seed 197 | 63 / 70 | 89.7% | 791.9 → 764.0 | 3.5% | 90.09 → 90.11 |
| Long-range, 21 wires, seed 53 (dense control) | — | — | 104.4 → 103.8 | — | 51.03 → 51.06 |
| Fixed pairs, 22 wires, seed 53 (small-factor control) | — | — | 0.348 → 0.344 | — | 8.24 → 8.17 |

Times and whole-process peak RSS are medians of eight fresh release processes per build and circuit. Build order alternated each trial. Timing covers the editor Run action including readout, and excludes circuit construction and drawing. Across the three long-range 22-wire circuits the fused build finished sooner in all 24 pairs. [Individual timing and RSS trials](grouped-pivot-trials.csv) · [Scan and entry counts](grouped-pivot-overlap.csv)

All 12,582,912 complex amplitudes matched the baseline byte for byte. Wire marginals and group orderings matched for all 66 wires, as did all 9,216 shots in order (1,024 per circuit at each of seeds 42, 53 and 314159). The largest absolute amplitude error against the independent Qulacs complex128 statevectors was 6.52 × 10⁻¹⁰, without phase alignment. [Per-circuit checks](grouped-pivot-checks.csv)
