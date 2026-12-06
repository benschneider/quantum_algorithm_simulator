# Stretching the hydrogen molecule

The [angle batch comparison](angle-batch.md) measures per-lane layout reuse on recorded H₂ trials and verifies the resulting optimizer sequence.

This reference calculation follows two electrons in two spatial orbitals as two fixed hydrogen nuclei move apart. It uses the ground-state singlet sector of the published Bravyi–Kitaev Hamiltonian in the minimal STO-6G basis. Symmetries reduce the four spin orbitals to two register qubits. Distances and six Pauli coefficients come from nine rows of O’Malley et al., Table I, with the Hamiltonian defined in Eq. A6. The identity coefficient includes the geometry-dependent proton–proton repulsion in the total energy. The table rounds its coefficients to four decimal places. [Paper and Table I](https://arxiv.org/pdf/1512.06860#page=13) · [Publication](https://doi.org/10.1103/PhysRevX.6.031007) · [Input coefficients](h2_terms.csv)

![Hydrogen bond-stretch potential energies](h2-stretch.png)

| H–H distance (Å) | Hartree–Fock (Eh) | Quantsim variational total (Eh) | Exact diagonalization (Eh) |
|---:|---:|---:|---:|
| 0.50 | −1.053200 | −1.065392 | −1.065392 |
| 0.75 | −1.124600 | −1.145599 | −1.145599 |
| 1.50 | −0.919000 | −1.006655 | −1.006655 |
| 2.85 | −0.676900 | −0.942973 | −0.942973 |

As the bond stretches, the doubly excited determinant makes a larger contribution to the ground state. Mixing it with the Hartree–Fock determinant lowers the computed energy by 0.0210 Eh at 0.75 Å and 0.2661 Eh at 2.85 Å. The minimum among the nine sampled geometries occurs at 0.75 Å. Lines in the plot connect the calculated points. [All nine energies and errors](energies.csv)

## Circuit and checks

The register ordering is |q₁q₀⟩, with Hartree–Fock represented by |01⟩. X on q₀, Ry(θ) on q₁ and CX from q₁ to q₀ prepare cos(θ/2)|01⟩ + sin(θ/2)|10⟩. This spans the two coupled singlet configurations. With one Ry gate, every term mean is a constant plus sine and cosine. Three circuit evaluations determine the minimizing angle at each geometry. A fourth evaluation at each minimum checks the resulting energy. The worker reuses the same public MPS Pauli expectation plan across all angles and all geometries. The plan batches Z₀, Z₁, Z₀Z₁, X₀X₁ and Y₀Y₁, with the identity contribution added separately. [Rust worker](h2.rs)

A separate NumPy calculation builds the full four-state matrix from Kronecker products of Pauli matrices, diagonalizes it, and checks each term in its lowest eigenvector. Across nine geometries, the maximum discrepancy from this reference was 2.22 × 10⁻¹⁶ Eh in total energy and 4.45 × 10⁻¹⁶ in a term mean. These errors quantify agreement for the tabulated model. The basis approximation and coefficient rounding determine its physical accuracy.

We also sent the native X/Ry/CX circuit through the public automatic amplitude API at each optimum. All nine selected `Compact`. Its parameter is stored as f32, and the maximum term-mean difference from the reference was 7.42 × 10⁻⁸. This small continuously parameterized circuit exercises the existing variational and compact paths. The [cut-rank experiment](../cut-rank/README.md) addresses a different circuit structure. [Independent verification](run.py)

## How accurate is the molecular energy reference?

On December 4, 2026 we checked all nine geometries against the analytic ground energy of the published two-qubit Hamiltonian. Each parity block is a 2 × 2 real matrix. We evaluated its smaller eigenvalue at 80-decimal precision using the printed coefficients directly. The public compact circuit's normalized energy differed by at most 8.25 × 10⁻¹⁶ Eh. Its largest eigenstate residual ‖Hψ − Eψ‖ was 2.21 × 10⁻⁸ Eh. At an energy minimum a small state error affects the energy only at second order. The f64 MPS energy differed by at most 3.23 × 10⁻¹⁶ Eh. [Nine geometries and residuals](energy-accuracy.csv) · [Independent calculation](energy_accuracy.py)

For the energy to stretch H₂ from 0.75 to 1.50 Å, the choice of orbital basis had a much larger effect.

| Fixed-nuclei model | Stretch energy (Eh) |
|---|---:|
| Published four-decimal STO-6G Hamiltonian, analytic ground state | 0.13894435 |
| PySCF full CI, regenerated STO-6G integrals | 0.13917880 |
| PySCF full CI, regenerated cc-pVTZ integrals | 0.10613286 |

PySCF 2.10.0 included both electrons and every orbital in each basis. Direct application of the integral Hamiltonian to its returned eigenvector gave a residual below 5.5 × 10⁻¹² Eh across both bases. Regenerating the minimal-basis integrals changed this energy difference by 0.00023445 Eh. Enlarging the orbital basis changed it by 0.03305 Eh, about 21 times the paper's illustrative chemical-accuracy target of 0.0016 Eh. This second calculation measures sensitivity to basis choice. A physical prediction at that tolerance would need evidence of basis convergence and a model appropriate to the intended observable. [O’Malley et al., corrected Hamiltonian and target](https://arxiv.org/abs/1512.06860v2) · [PySCF full CI](https://pyscf.org/user/ci.html)

The [orbital-basis sweep](basis-sweep.md) compares the same stretch with a published fixed-nuclei reference. The [orbital-pair experiment](pair-orbitals.md) measures how much of the larger-basis accuracy survives in a Quantsim circuit.

The nine-geometry sweep measures the cost of reusing an Ry/CX circuit across trial states and distributing bond lengths across workers for 28 and 60 orbitals. [Generation, memory and CPU use by process](workspace-loads.md) · [Previous sweep](workspace-current.md) · [Original comparison](trial-sweep.md)

## Replay

Run from the repository root with NumPy and the pinned Cargo dependencies installed. For the plot, add `--plot /tmp/h2-stretch.png` in an environment with Matplotlib.

```sh
python3 docs/benchmarks/chemistry-readout/run.py /tmp/h2-energies.csv
```

To repeat the analytic and orbital-basis checks, add `--accuracy /tmp/h2-accuracy.csv` to the replay command in an environment with PySCF 2.10.0.

## H₂ energy across trial angles through the production engine

6 December 2026 · [All angles](h2-landscape-points.csv) · [Shot budgets and fitted minima](h2-landscape-summary.csv) · [Term values, derivatives, amplitudes, seeds and counts](h2-landscape-raw.csv.gz).

![H₂ trial energies at two distances and sampling error across all nine distances](h2-landscape.png)

Use the same nine geometries and rounded coefficients from [O'Malley et al., Table I](https://arxiv.org/pdf/1512.06860#page=13). The reference is an independent four-dimensional Pauli matrix, with trial state cos(θ/2)|01⟩ + sin(θ/2)|10⟩. Check that the minimum in this sector is the lowest eigenvalue of the full matrix at every distance. Evaluate 65 angles from −π through π inclusive and the nine independently determined minimizing angles, using the same angle list for every method. The point table reports the grid and each geometry's own minimum. This verifies the finite Hamiltonian and its readout. It does not test the accuracy of the orbital basis, measured bond energies or physical hardware.

The [Rust worker](h2_landscape.rs) compiles five production Pauli response plans once for X₀, Ry₁(θ), CX₁→₀. It also translates the same preparation to the public circuit gate representation. The response plan is chosen explicitly for expectations and gradients. The public amplitude and compact sampling planners choose the state representations. Actual sampling used product and grouped states. One Z measurement supplies Z₀, Z₁ and ZZ, a pair of H gates supplies the XX setting, and S† then H on each wire supplies YY. S† is implemented with S then Z. The identity is added classically. State preparation, term means and shots are independent of the coefficients at fixed θ, so the same results serve all nine geometries.

| Maximum absolute difference across the sweep | Measured |
|---|---:|
| Response plan energy vs direct matrix | 4.45 × 10⁻¹⁶ Eh or less |
| Response plan derivative vs differentiated trial vector | 4.45 × 10⁻¹⁶ Eh/rad or less |
| Public circuit energy from exact probabilities after basis changes vs direct matrix | 1.48 × 10⁻⁷ Eh |
| Readout energy vs matrix expectation of the prepared public state | 4.78 × 10⁻⁹ Eh |
| Matrix expectation of the prepared public state at each minimizing angle vs eigenvalue | 1.12 × 10⁻¹⁵ Eh or less |

The response plan uses binary64. The authored circuit uses binary32 angles and rotation entries. Comparing with an ideal rotation at the rounded angle still leaves a maximum energy error of 8.16 × 10⁻⁸ Eh after basis changes. The energy of the prepared state is stationary at the minimum, which explains why the minima alone give a much tighter comparison. At 0.75 Å the opposite angles −π/2 and +π/2 have the same Z probabilities and yield −0.5284 and −0.1644 Eh. The XX and YY terms distinguish the states. The exact ground energy at this distance is −1.1455991241 Eh at −0.2297437123 rad.

| Shots per setting | Shots per angle per repeat | Observed grid RMS (mEh) | Predicted RMS (mEh) | Mean excess energy of fitted angle (µEh) |
|---:|---:|---:|---:|---:|
| 256 | 768 | 29.390 | 28.497 | 15.65 |
| 1,024 | 3,072 | 14.528 | 14.248 | 4.53 |
| 4,096 | 12,288 | 7.421 | 7.124 | 1.92 |

Use 16 seeded repeats, with separate streams for every angle, setting and repeat. Smaller budgets are prefixes. Replay one full ordered stream per setting and angle, and check every histogram total. The RMS compares individual repeats with the exact gate readout over all geometries and 65 grid points. Its prediction uses the variance of the jointly weighted outcome in each setting, including covariance. Reweighting the same counts correlates errors between geometries. Orange points in the first two panels use one repeat at 4,096 shots per setting. Fit a constant, sine and cosine to 64 distinct periodic grid points per repeat, excluding the known minima. Score the inferred angle using the direct matrix to separate angle selection from energy measurement noise. The last column uses 64 times the per-angle budget and the known single-rotation functional form. At 4,096 shots per setting the worst excess was 34.10 µEh. This fit is specific to a single occurrence of the varying rotation.

### Transfer to manganese

The shared trial circuit, reusable observables, independent direct reference and covariance checks transfer. We decomposed the three six-orbital common-frame def2-TZVPD spin blocks in the [manganese benchmark](catalyst/MANGANESE.md) into Pauli strings with a 10⁻¹² Eh cutoff, following the existing ordering and shifted padding. Reconstruction error was below 1.3 × 10⁻¹⁵ Eh in Frobenius norm. The ion needs 135 nonidentity terms on four qubits and each neutral needs 527 on five qubits. Greedy grouping uses 41 and 122 local settings respectively. In each case the count of strings acting on every wire equals the number of settings, giving a matching lower bound for grouping these strings by compatible single-wire Pauli axes. Changing the encoding, padding or measurement scheme may change the cost. This diagnostic counts measurements for that particular operator representation. We did not sample manganese or run a manganese variational search in this extension. Direct Hamiltonian application remains useful on the simulator. [Counts](catalyst/manganese_pauli_count.csv) · [Diagnostic](catalyst/manganese_pauli_count.py).

Run `python h2_landscape.py` in this directory with NumPy, Rust and the cached build dependencies. Use `python h2_landscape.py --replay` to audit the saved raw results and regenerate both tables without compiling. Run `python h2_landscape_plot.py` with Matplotlib to regenerate the chart. The manganese diagnostic uses `python catalyst/manganese_pauli_count.py "$cache"` with the original integral cache described in the manganese notes.
