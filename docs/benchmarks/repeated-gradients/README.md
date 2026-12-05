# Repeated energy and gradient evaluations

Each call takes a new vector of angles and returns the energy and its derivative with respect to every angle. The circuit topology and observable stay fixed. There is no optimizer, sampling or molecular integral generation in the timing.

The reverse plan now discovers [observable cones on mixed and shuffled circuits](mixed-cones.md) from the gates and local Pauli terms. The [chain and ladder sweep](tuned-gradients.md) measures single-plan selection, native worker scaling and numerical accuracy. The [original window experiment](observable-windows.md) provides the fixed-schedule Ising comparison. The [eight-round profile](deep-chain.md) measures reuse of gradient contractions on the canonical MPS path.

## Active-wire crossover, December 4, 2026

For diagonal fixed gates, only wires with a nonzero Ry angle enter the active state vector. With *k* distinct active wires it has *D* = 2ᵏ amplitudes. All nonzero rotations on the same wire share that dimension. A derivative on a spectator wire uses a separate row of *D* coefficients. The selector admits extensions beyond two nonzero angles when *k* ≤ 10, *D* × (number of nonzero Ry angles) ≤ 16,384, and the spectator rows fit in 8 MiB. At 512 wires and *k* = 10 the spectator rows alone take exactly 8 MiB. The one- and two-angle paths retain their prior eligibility.

| Nonzero Ry | Distinct wires | Previous, ms | Selected, ms | Peak RSS, MiB, previous / selected |
|---:|---:|---:|---:|---:|
| 3 | 1 | 22.54–23.07 | 0.047–0.049 | 31.59 / 4.41–4.48 |
| 6 | 2 | 22.67–23.11 | 0.066 | 31.55–31.58 / 4.38 |
| 6 | 4 | 22.43–22.47 | 0.165–0.170 | 31.52–31.58 / 4.39 |
| 6 | 6 | 22.30–22.48 | 0.619–0.639 | 31.53–31.55 / 4.97–5.08 |
| 12 | 4 | 22.19–22.69 | 0.226–0.232 | 31.58–31.59 / 4.39 |
| 8 | 8 | 22.16–22.29 | 3.384–3.412 | 29.53–31.55 / 6.42–6.52 |
| 27 | 9 | 22.20–22.21 | 13.17 | 31.44–31.53 / 8.42–8.45 |
| 10 | 10 | 22.30–22.70 | 13.54–13.65 | 31.58–31.59 / 12.50–12.56 |
| 16 | 10 | 22.06–22.15 | 17.90–17.94 | 26.69–31.50 / 12.52–12.56 |
| 17 | 10 | 22.01–22.02 | 22.08–22.12 (fallback) | 31.53–31.55 / 28.88–31.53 |
| 11 | 11 | 21.95–22.09 | 21.95–22.04 (fallback) | 31.50–31.55 / 23.12 |

Each row shows the range across two placements, one on contiguous central wires and one spread to the ends of the open 512-wire chain, with different finite angles. The 12-rotation, six-wire spread case includes a 1e−12 angle. Each measurement uses ten interleaved fresh processes per engine. Runtime is median per energy and all 1,536 gradients after a warm-up. RSS is the largest whole-process reading per placement. A separate replay changed all 43 points on one plan. Including plan construction and the first evaluation, three rotations on one wire took 0.882 ms versus 24.15 ms previously, twelve rotations on four wires took 1.067 ms versus 24.19 ms, and eight rotations on eight wires took 4.378 ms versus 23.98 ms. The twelve-wire fallback took 23.90 ms versus 23.92 ms previously. [All 940 final measurements](active-wire-trials.csv)

Every energy and all 66,048 gradient components per engine were checked against a 60-digit dense adjoint evaluated in each observable term's causal cone. The reference also agreed with full-state dense evaluation at eight wires within 5e−59 for all 29 small inputs. Across the 37 points within the selector budgets, maximum gradient error fell from 1.45e−13 to 2.72e−15 and maximum energy error from 2.85e−13 to 2.65e−14. All 37 energies rounded to the nearest binary64 reference value, compared with ten previously. Compensated summation of the norm and energy also kept the 50 original and holdout eight-wire parameter vectors within their existing tolerances. Their worst energy errors were 1.31e−15 and 1.84e−15 respectively, with worst gradient errors of 1.47e−15 and 2.01e−15. For all six out-of-budget points every output matched the previous engine bit for bit, including both 17-rotation ten-wire cases. [Per-point accuracy and fallback agreement](active-wire-accuracy.csv)

The earlier three-trial crossover pilot forced the active representation up to ten wires. On ten adjacent wires, 10, 20 and 30 nonzero rotations took 15.64, 21.55 and 30.84 ms respectively, against 22.85, 22.57 and 22.26 ms on the previous engine. At nine wires and 27 rotations, the active representation still took 13.65 ms versus 22.60 ms. Those measurements motivated the conservative work budget. On these 30 pilot angle vectors the maximum error across 46,080 derivatives was 6.23e−15 for the experimental kernel and 9.40e−14 previously. These crossovers were measured for this circuit family on the native benchmark machine. [90 exploratory pilot measurements](active-wire-pilot.csv)

Run `python3 docs/benchmarks/repeated-gradients/active_wire_bench.py /tmp/qs-active-wires` for the final comparison against `923dabf`. Add `--pilot` to rebuild the original pre-selector kernel from that commit and replay the calibration.

## Two active rotations, December 4, 2026

With two nonzero Ry rotations and diagonal fixed gates, the ket has at most four occupied bitstrings. A derivative on another wire can be evaluated by also tracking a flip on that wire. The 512-qubit benchmark changes both angles and their locations between calls on the same compiled plan.

| Active rotations | Reused plan, µs | Peak RSS, MiB | Build + first call, ms | Peak RSS, MiB |
|---|---:|---:|---:|---:|
| Same wire | 22975.27 → 48.88 | 35.05 → 4.41 | 24.584 → 0.872 | 19.88 → 4.36 |
| Neighboring wires | 22908.86 → 58.45 | 31.56 → 4.38 | 24.977 → 0.904 | 19.88 → 4.31 |
| Separated wires | 23068.14 → 59.58 | 34.33 → 4.44 | 25.117 → 0.901 | 19.84 → 4.28 |
| One nonzero angle | 29.93 → 30.95 | 4.34 → 4.38 | 0.870 → 0.858 | 4.33 → 4.28 |
| All angles zero | 13.48 → 13.16 | 4.38 → 4.39 | 0.895 → 0.844 | 4.34 → 4.38 |

Each cell compares commit `8c28796` with the two-rotation path. Ten fresh single-threaded processes per method alternated run order. Time is the median and RSS is the highest whole-process reading. Reused-plan trials timed two evaluations after warm-up. The same-wire pair includes an interior wire and the left endpoint. The neighboring cases cross a site boundary or share a paired site, and both encounter a CZ while the two wires can be occupied. The separated cases use the two ends or an interior rotation of 1e−12 paired with a rotation on wire 1. First-call trials build the gate schedule and plan, then evaluate the first point of each group without warm-up. [All 200 trials](two-rotation-trials.csv)

All 9,216 gradient components for the six two-angle points were checked by independently evolving each ±π/2 parameter shift at 60 digits. Each shifted circuit occupies at most eight explicit basis states. Worst component error fell from 4.83e−14 to 4.72e−16. The current energy was the nearest binary64 value to the reference on all six points, compared with three previously. All 3,072 components and both energies at the zero- and one-angle controls matched the earlier engine bit for bit. At eight wires the sparse parameter-shift reference agreed with a 60-digit full-state adjoint to within 2.62e−59 across the eight points. A third nonzero angle of 1e−12 selected the previous fallback in the tested circuit and preserved its complete output. [Per-point energy, maximum and RMS gradient errors](two-rotation-accuracy.csv)

Run `python3 docs/benchmarks/repeated-gradients/one_rotation.py /tmp/qs-two-rotation --two` using the dependencies below.

## A single active rotation, December 4, 2026

With diagonal fixed gates and exactly one nonzero Ry, the ket occupies at most two bitstrings. Each independent Ry derivative also needs the bitstrings obtained by flipping its own wire. The plan tracks the relative phases on those branches, including the phase from a CZ between two occupied neighbors. The active rotation can move to a different layer or wire between evaluations of the same plan.

| 512-qubit Ising, energy and all 1,536 gradients | Time at `b075f13` | Time with one-rotation path | Peak RSS, previous / current |
|---|---:|---:|---:|
| Reuse one plan, change the active rotation each call | 23.124 ms | 29.61 µs | 35.25 / 4.47 MiB |
| Build plan and evaluate once, middle-layer center rotation | 24.963 ms | 0.918 ms | 19.55 / 4.31 MiB |
| Reuse one plan, all rotations zero | 13.91 µs | 13.68 µs | 4.47 / 4.50 MiB |
| Build plan and evaluate once, all rotations zero | 0.827 ms | 0.852 ms | 4.28 / 4.27 MiB |

Ten fresh single-threaded processes per method and row alternated run order. Timings are medians, memory is maximum whole-process RSS. The first row evaluates four changing points on one compiled plan after a warm-up. The first-call rows include constructing the gate schedule and plan with no warm-up. [Raw trials](one-rotation-trials.csv)

| Active angle, zero-based layer and wire | Worst gradient error, previous / current | Current energy error |
|---|---:|---:|
| +0.7, layer 0 wire 0 | 2.48e−14 / 1.82e−16 | 1.99e−14 |
| −1.2, layer 1 wire 256 | 1.89e−14 / 4.76e−16 | 1.61e−14 |
| +2.1, layer 2 wire 511 | 2.76e−14 / 1.82e−16 | 5.64e−15 |
| +1e−12, layer 1 wire 255 | 1.96e−16 / 1.82e−16 | 1.50e−14 |
| All zero | 1.96e−16 / 1.96e−16 | 0 |

The independent 60-digit parameter-shift reference applies each ±π/2 shift and evolves at most four explicit basis states. All 7,680 gradient components and five energies were checked. Every current energy rounded to the nearest binary64 reference value. The previous implementation returned the adjacent binary64 value for the 1e−12 point. Eight-wire controls cross-checked the sparse reference against a 60-digit dense adjoint to within 1e−55 and verified that a second nonzero angle of 1e−12 preserved the previous fallback result bit for bit. [Energies, maximum and RMS gradient errors](one-rotation-accuracy.csv)

Run `python3 docs/benchmarks/repeated-gradients/one_rotation.py /tmp/qs-one-rotation` with Python 3.12+, NumPy, mpmath and the locked Cargo dependencies.

## Zero-angle gradients and MPS cuts, December 4, 2026

The three-layer Ising chain starts in the all-zero state. At exactly zero Ry angles, differentiating one rotation creates a single excitation. The fixed gates conserve excitation number, so its full contribution to the derivative fits in one complex coefficient per wire. The production reverse plan propagates these coefficients and recomputes every derivative on each call.

| 512-qubit reverse pass | Time per energy + 1,536 gradients | Peak RSS | Absolute energy error | Worst absolute gradient error |
|---|---:|---:|---:|---:|
| Canonical MPS, center at right edge | 3.593 ms | 5.25 MiB | 0 | 3.035e−13 |
| Center one site to the left | 3.569 ms | 5.25 MiB | 0 | 3.029e−13 |
| Center at midpoint | 3.737 ms | 5.47 MiB | 1.819e−11 | 3.038e−13 |
| Canonical MPS, QR threshold divided by four | 3.623 ms | 5.22 MiB | 0 | 3.035e−13 |
| Single-excitation reverse pass | 13.10 µs | 4.28 MiB | 0 | 1.961e−16 |

The two center experiments canonicalize the observable-applied state from both ends to the specified site. They keep wire pairing, gate order, bond caps and rank threshold fixed. The threshold experiment keeps the original center and changes only the pivoted QR rank cutoff. The worst component in all four canonical runs was layer 0, wire 10. The midpoint also perturbed the energy. At 128 wires the single-excitation pass reduced worst gradient error from 6.932e−14 to 1.961e−16, runtime from 866.0 µs to 3.70 µs and peak RSS from 3.47 to 2.83 MiB.

Ten fresh single-threaded processes per width and method each ran one warm-up and four timed evaluations on the same zero point. The table reports the median evaluation time and the largest whole-process RSS. The timer excludes plan construction and includes energy and the complete gradient. The 60-digit oracle checks every component against −0.7 cos(Σφ), summing the remaining phases for that wire and layer. At eight wires, an independent 60-digit dense adjoint reproduced the oracle to within 1e−56. Dense checks also covered a single angle of 1e−12 and a seeded nonzero vector. For those inputs production reproduced every canonical output bit for bit. [All trials](zero-angle-cut-trials.csv) · [Errors at both widths, including RMS and worst wire](zero-angle-cut-accuracy.csv)

For a caller evaluating the 512-wire circuit once, constructing the gate schedule and reverse plan plus the first energy and all gradients took 4.485 ms with canonical MPS and 0.815 ms with the single-excitation pass (5.50×). Peak RSS was 5.11 and 4.14 MiB respectively. Ten fresh processes per method alternated run order with no warm-up. Worker startup, reading the input file and constructing the benchmark's common observable coefficients are outside this timer. [First-call trials](zero-angle-first-call.csv)

Run `python3 docs/benchmarks/repeated-gradients/zero_angle_cuts.py /tmp/qs-cuts` with Python 3.12+, NumPy, mpmath and the locked Cargo dependencies. The driver builds all four canonical variants from commit `3eda01c` and the production worker from the current checkout.

## Shallow CZ circuits, December 4, 2026

The uncapped MPS reverse plan can carry a CZ across two neighboring sites as two exact terms, one for each value of its control bit. Each such crossing doubles the bond on that cut. When every cut fits in eight entries, the evaluator carries these terms through the forward calculation and differentiates their contractions directly. It measures the full squared norm because these tensors need not be isometric. Only the sites with rotations need checkpoints. [Implementation](../../../crates/quantsim_core/src/core/paired_site/reverse/deferred.rs)

One crossing on each of many cuts can qualify. A fourth crossing on a single cut, or a general two-site unitary across a cut, uses canonical MPS. A plan also uses canonical MPS when its fixed gates permute computational basis states up to phases and every Ry angle is an integer multiple of π. The derivatives are still evaluated. The two-qubit H₂ circuit fits in one site; its overlap uses a direct local dot product.

The table compares release builds against `98437e9` on the original 292 energies and 1,408 independent gradient components. Errors are absolute differences from the 60-digit reference. Times are medians over eight fresh single-threaded trials per method and width. RSS is the highest process peak across trials. [Maximum and RMS errors](deferred-cz-accuracy.csv) · [Timings and peak memory](deferred-cz-trials.csv)

| Circuit | Time per energy and full gradient, previous → current | Peak RSS (MiB) | Maximum energy error | Maximum gradient error |
|---|---:|---:|---:|---:|
| H₂, 2 qubits | 1.083 → 0.913 µs | 2.45 → 2.47 | 4.76e−16 → 4.76e−16 | 2.21e−16 → 2.21e−16 |
| Ising, 8 qubits | 0.377 → 0.221 ms | 3.14 → 2.94 | 6.13e−15 → 1.42e−15 | 6.64e−15 → 1.12e−15 |
| Ising, 16 qubits | 4.937 → 0.629 ms | 4.36 → 3.38 | 1.12e−14 → 3.62e−15 | 9.75e−15 → 1.39e−15 |

The second sweep used 106 additional parameter vectors and 1,362 derivatives, including all-zero and all-π/2 controls. On sixteen qubits the maximum energy error fell from 6.56e−15 to 1.65e−15 and the maximum gradient error from 1.24e−14 to 5.82e−15. The zero-angle canonical control reproduced the previous output for every component. The rank-eight admission bound applies per cut and was tested at its boundary. Larger allowable ranks have not been benchmarked here.

In a separate single-process spot check at 512 qubits and zero angles, expanding every CZ cost 27.1 ms and 31.3 MiB. The production selector used canonical MPS at 4.25 ms and 5.28 MiB and reproduced the previous energy and every derivative. For this control the exact energy is 1−n. A single-excitation tangent acquires only the remaining local phases, giving each derivative as −0.7 times the cosine of their sum. Against a 60-digit evaluation of this expression the maximum error was 3.03e−13 with canonical MPS and 1.96e−16 with unconditional expansion. This control exposes a real memory–accuracy trade-off. [128- and 512-qubit controls](deferred-cz-basis-controls.csv)

Run `python3 docs/benchmarks/repeated-gradients/precision_bench.py /tmp/qs-deferred --deferred --holdout` for both reference sweeps.

## Production norm correction, December 4, 2026

The uncapped unitary reverse pass now reads the squared norm from the MPS orthogonality center. It uses that one factor to normalize the observable contraction and every independent Ry derivative. The identity coefficient is added separately. The unitary circuit has a parameter-independent norm in exact arithmetic.

Eight fresh single-threaded trials per method and width compared the previous implementation at `ef9b928` with the production implementation. Each trial repeated the original angles four times. The table reports median time per energy and full gradient, highest process RSS, and maximum absolute errors against the 60-digit reference. All 292 energies and 1,408 gradient components passed for both implementations. [Raw timings](normalized-timings.csv) · [Maximum and RMS errors](normalized-accuracy.csv)

| Circuit | Time per call, previous → corrected | Peak RSS, MiB | Maximum energy error | Maximum gradient error |
|---|---:|---:|---:|---:|
| H₂, 2 qubits | 1.080 → 1.044 µs | 2.47 → 2.42 | 4.76e−16 → 4.76e−16 | 2.23e−16 → 2.21e−16 |
| Ising, 8 qubits | 375.2 → 373.8 µs | 3.14 → 3.11 | 3.23e−14 → 6.13e−15 | 2.00e−14 → 6.64e−15 |
| Ising, 16 qubits | 4.896 → 4.880 ms | 4.44 → 4.36 | 8.13e−14 → 1.12e−14 | 3.78e−14 → 9.75e−15 |

On H₂ the maximum energy error stayed constant and RMS gradient error changed from 7.50e−17 to 8.05e−17. Both maximum and RMS errors fell on the Ising circuits. Their median runtimes changed by less than 0.4%. A regression test injects a small, known common scale to verify the energy offset and both derivative slots independently.

Run `python3 docs/benchmarks/repeated-gradients/precision_bench.py /tmp/qs-production-norm --production` with Python 3.12+, NumPy, mpmath and the locked Cargo dependencies. The production mode builds the checkout directly and compares it to a clean archive of `ef9b928`.

The separate four-method rerun used five fresh single-threaded trials per method and width. Each cell gives median time per full evaluation and highest process RSS. The dense workers include the Qulacs Python runtime. All four methods passed the 60-digit comparison at every angle. [All 60 method trials and reference errors](normalized-method-trials.csv)

| Circuit | MPS reverse | MPS shift | Qulacs dense shift | Qulacs dense backprop |
|---|---:|---:|---:|---:|
| H₂, 2 qubits | 1.15 µs / 2.23 MiB | 6.98 µs / 2.23 MiB | 5.81 µs / 15.44 MiB | 11.36 µs / 15.50 MiB |
| Ising, 8 qubits | 0.371 ms / 2.95 MiB | 4.69 ms / 2.56 MiB | 1.62 ms / 15.47 MiB | 0.180 ms / 15.52 MiB |
| Ising, 16 qubits | 4.90 ms / 4.28 MiB | 46.01 ms / 2.66 MiB | 1,460 ms / 16.48 MiB | 74.50 ms / 25.48 MiB |

For this rerun, use `python docs/benchmarks/repeated-gradients/bench.py /tmp/qs-methods.csv --reference-python python3` with Qulacs in the worker interpreter and NumPy and mpmath in the reference interpreter.

## Initial reusable MPS reverse pass, December 4, 2026

Each cell gives the median time for one energy and its full gradient, followed by the highest process RSS across five fresh single-threaded trials. All four methods ran again on the original angles. [All 60 measurements and error maxima](reverse-trials.csv)

| Circuit | Angles | Points | Quantsim MPS shift | Quantsim MPS reverse | Qulacs dense shift | Qulacs dense backprop |
|---|---:|---:|---:|---:|---:|---:|
| H₂ at 0.75 Å, 2 qubits | 1 | 256 | 6.85 µs / 2.25 MiB | 1.13 µs / 2.27 MiB | 5.76 µs / 15.45 MiB | 11.27 µs / 15.50 MiB |
| Ising, 8 qubits | 24 | 24 | 4.68 ms / 2.56 MiB | 0.371 ms / 2.95 MiB | 1.62 ms / 15.44 MiB | 0.180 ms / 15.53 MiB |
| Ising, 16 qubits | 48 | 12 | 45.43 ms / 2.61 MiB | 4.79 ms / 3.88 MiB | 1,439 ms / 16.38 MiB | 73.23 ms / 22.47 MiB |

The reverse pass reduced the eight-wire runtime ratio to dense backpropagation from 26.0× to 2.07×. At sixteen wires it used 1.27 MiB more peak RSS than MPS shift and cut evaluation time by 9.48×. It took one forward preparation and one backward sweep for all 48 derivatives. The memory difference includes the saved layer inputs, the backward state, and contraction workspace.

| MPS reverse agreement | Max energy error vs dense backprop | Max component error vs dense backprop | Max energy error vs MPS shift | Max component error vs MPS shift |
|---|---:|---:|---:|---:|
| H₂ at 0.75 Å, 2 qubits | 4.44e−16 | 2.22e−16 | 4.44e−16 | 4.44e−16 |
| Ising, 8 qubits | 3.55e−14 | 1.82e−14 | 1.24e−14 | 9.55e−15 |
| Ising, 16 qubits | 6.57e−14 | 5.62e−14 | 2.49e−14 | 1.23e−14 |

Checks cover all 292 distinct parameter vectors and 1,408 gradient components per trial. Errors are absolute. H₂ energies use hartree and derivatives use hartree per radian.

## Earlier precision experiments

Four isolated builds of `ef9b928` tested the source of the Ising errors. Compensating the final contractions cost 1.4–2.0% on Ising with little change in the largest errors. Tightening the QR rank tolerance from dimension × machine epsilon to machine epsilon times the same matrix norm left the maximum errors unchanged at the precision shown. Norm correction gave the largest improvement and led to the production change above. [Error maxima and RMS errors](precision-accuracy.csv) · [All 96 original timing trials](precision-trials.csv)

The independent reference uses the analytic H₂ expectation and decimal state vectors for Ising, with the full eight-qubit register and each observable’s causal cone at sixteen qubits. It evaluates the ideal unitary circuit for the same binary64 input angles and weights. Repeating it at 40 and 60 decimal digits changed every energy and derivative by less than 1.2 × 10⁻³⁸. A parameter shift verified one derivative at the first point of each width. [Reference implementation](precision_reference.py)

To replay the four original candidates, run `python3 docs/benchmarks/repeated-gradients/precision_bench.py /tmp/qs-precision` from the repository. It builds the candidates in temporary copies and compares the full output vectors to the 60-digit reference.

## Original parameter-shift baseline

Five trials per case on macOS 27.2.1 arm64, native release Rust 1.99.1 and Qulacs 0.6.14 through Python 3.11.9. Each cell reports the median time per energy and full gradient, followed by the highest process RSS across the five trials. The 256 H₂ points, 24 eight-wire points and 12 sixteen-wire points were repeated across trials. [Raw timings, memory and agreement](trials.csv)

| Circuit | Independent angles | Quantsim MPS shift | Qulacs dense shift | Qulacs dense backprop |
|---|---:|---:|---:|---:|
| H₂, 2 wires | 1 | 6.96 µs / 2.13 MiB | 5.89 µs / 15.77 MiB | 11.49 µs / 15.66 MiB |
| Ising, 8 wires | 24 | 4.734 ms / 2.48 MiB | 1.646 ms / 15.45 MiB | 0.182 ms / 15.59 MiB |
| Ising, 16 wires | 48 | 45.76 ms / 2.56 MiB | 1,475 ms / 16.52 MiB | 74.66 ms / 25.52 MiB |

| Circuit | Largest Quantsim energy error | Largest Quantsim gradient-component error |
|---|---:|---:|
| H₂, 2 wires | 3.33 × 10⁻¹⁶ Eh | 4.44 × 10⁻¹⁶ Eh/rad |
| Ising, 8 wires | 2.31 × 10⁻¹⁴ | 1.82 × 10⁻¹⁴ |
| Ising, 16 wires | 4.09 × 10⁻¹⁴ | 5.20 × 10⁻¹⁴ |

At eight wires dense backpropagation was 26.1 times faster than MPS parameter shift. At sixteen wires MPS took 61% of dense backpropagation's time even with 97 state preparations per vector. This reversal applies to the tested shallow chain. Both width and parameter count grew between measurements. These measurements motivated the reverse-pass trial above. The earlier tied-angle timings answer a different gradient request.

## Circuits

* **H₂ at 0.75 Å.** The two-qubit X, Ry, CNOT circuit uses the six published STO-6G coefficients in the [existing benchmark](../chemistry-readout/h2_terms.csv), including the identity contribution. The single free angle changes at every call.
* **Open Ising chain.** The energy is −0.7 Σ Xᵢ − Σ Zᵢ Zᵢ₊₁. Each of three layers applies an independently parameterized Ry followed by a fixed Z phase on every wire, then CZ on every neighboring pair. The fixed phases and observable follow the [Ising example](../../../crates/quantsim_core/examples/vqe_energy_probe.rs). Independent angles give a 24-component gradient at eight qubits and 48 components at sixteen. The earlier [window benchmark](../vqe-window-cones.md) returns one derivative for a shared angle.

## Methods

For the parameter-shift baseline, the native Rust worker prepares an uncapped paired-site MPS and reuses a public `LocalExpectationPlan` across every point and shift. It uses the exact single-gate parameter-shift identity for each Ry. Each call therefore prepares 1 + 2p states for p independent angles. Qulacs evolves the full complex state vector and reuses a parametric circuit and observable. One dense timing uses the same two shifts per angle. The other uses Qulacs backpropagation. Qulacs and Quantsim use opposite angle sign conventions, accounted for in both the forward circuit and the gradient. The fixed Z rotations differ by a global phase.

For the reverse pass, the caller compiles the wire layout, gate sequence, Pauli terms and weights into an `MpsReversePlan`. Each `evaluate(&angles)` prepares the MPS once and saves its state before each group of commuting Ry rotations. Applying the weighted Pauli sum produces a second MPS for the backward sweep. At each group, left and right partial contractions serve all independent derivatives, returned in circuit order. States and contractions are recomputed for changed angles. Only the gate and observable schedules persist across calls. The plan accepts fixed single-wire unitaries, fixed two-wire unitaries on a rung or neighboring leg, and independent Ry angles. The plan is opt-in. [Library implementation](../../../crates/quantsim_core/src/core/paired_site/reverse.rs)

Each width uses one deterministic set of independent angle vectors sampled uniformly from [−π, π] with Python seed 711 + width. All methods consume the same serialized inputs. Each trial runs each method in a fresh single-threaded process, in shuffled order. A complete untimed call warms each worker. The clock then covers all changed parameter bindings, preparations, observable readouts and derivatives. Plan construction, worker startup, result formatting and comparison are outside the timer. Peak resident set size is the high-water mark of the entire worker process, including startup. The four-method rerun reads each fresh child's peak using wait4. The Rust worker is a native binary and the Qulacs worker uses its Python binding, so absolute RSS includes different runtime overheads.

For every trial, the driver checks each finite energy and gradient component against full-state Qulacs backpropagation at the same point, with an absolute tolerance of 1e−10. The four-method rerun additionally checks all values directly against MPS parameter shift at the same tolerance. The dense shift comparison also exercises an independent gradient calculation on the reference backend.

## Replay

On macOS or Linux with Python 3.11+, Qulacs 0.6.14, and the project's locked Rust dependencies available locally, run from the repository root.

```sh
python docs/benchmarks/repeated-gradients/bench.py /tmp/repeated-gradient-trials.csv
```
