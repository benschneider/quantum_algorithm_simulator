# MgO⁻ detachment within ten seconds and four gigabytes

6 December 2026 · [Calculation](mgo_budget.py) · [Reproduce the sweep](mgo_sweep.py) · [Every geometry and run](mgo_runs.json) · [Budget and curve tests](test_mgo_budget.py)

## What we measured

The gas-phase reaction is MgO⁻ → MgO + e⁻. The primary target is the energy to go from the lowest vibrational level of the ground electronic doublet to the lowest vibrational level of the neutral singlet. This is also the electron affinity of MgO. [Gutowski et al. (2000)](https://doi.org/10.1103/PhysRevLett.85.3145) report 1.622 ± 0.010 eV. [Kim et al. (2001)](https://doi.org/10.1021/jp010331d) resolve the vibrational origins and report 1.630 ± 0.025 eV. [NIST](https://webbook.nist.gov/cgi/cbook.cgi?ID=B5109&Mask=877) also lists 1.610 ± 0.030 eV from [Cheng et al. (2013)](https://doi.org/10.1021/jp403134g), with the same value given for vertical detachment. Treat the reported uncertainties individually. The first two studies have overlapping authors. This is a molecular spectroscopy test. It gives no catalytic activity, reaction barrier or evidence about a bulk surface.

Use the same bond grid for both independently solved charge states, 1.70, 1.76, 1.82 and 1.88 Å. Fit a cubic to each curve, require a minimum within the grid, and use the curvature and the reduced mass of ²⁴Mg¹⁶O for a harmonic frequency. The affinity estimate is the neutral minimum minus the anion minimum plus half the difference in vibrational quanta. The vertical electronic energy uses the anion minimum geometry for both states. Experimental energies, frequencies and bond lengths do not enter the energy fit. The grid brackets the known bond region. Three-point controls use a quadratic. An unbracketed minimum in an intermediate model is reported as null. The frequency estimate ignores anharmonicity. The calculations use nonrelativistic electronic Hamiltonians and omit rotational, thermal and instrumental effects.

## What Quantsim solves

PySCF generates symmetry-constrained RHF orbitals for the neutral and ROHF orbitals for the anion. Use A₁ in the C₂ᵥ subgroup, targeting the ground Σ states at spin projections 0 and 1/2. Check total spin in every resulting state. Quantsim independently optimizes a real wavefunction in the active determinant basis, starting at the lowest diagonal determinant. Its ideal f64 conditional Ry state preparation and analytic gradient drive L-BFGS in Walsh-transformed coordinates. All amplitudes in the specified symmetry sector can vary. PySCF supplies the projected matrix. No PySCF eigenvector initializes the Quantsim search. Check energy, overlap with the independent active CI result, spin and the residual using a separate matrix-free Hamiltonian application. This uses the existing native state and gradient kernels in a hybrid driver. It does not time sampled measurements or the editor. The solver and chemistry model were chosen explicitly for this experiment. Production dispatch is unchanged.

**Composite estimate.** Keep six doubly occupied core orbitals fixed and correlate eight neutral or nine anion electrons. At each geometry take the Quantsim energy in eight canonical spatial orbitals, add the CCSD(T) energy in all noncore orbitals, and subtract the CCSD(T) energy restricted to those same eight orbitals. This subtracts the part already counted. The correction assumes the error of CCSD(T) from higher excitations can be estimated in the small space. PySCF supplies both coupled-cluster calculations, restricted for the neutral and unrestricted from the ROHF reference for the anion. The sum is an approximation without a variational bound. The raw results also include the uncorrected active-space and valence CCSD(T) curves. No coefficient is fitted to spectroscopy. We developed the composite after seeing the discrepancy of the perturbation model, so this is an exploratory comparison with known reference values.

**Alternative correlation treatment.** Optimize orbitals with PySCF CASSCF, solve the final active space independently with Quantsim and supply its CI vector to strongly contracted NEVPT2 in the canonicalized natural orbital frame. Seven active orbitals use six or seven active electrons. Eight use eight or nine. NEVPT2 includes excitations involving inactive orbitals. The composite and perturbation models differ in orbitals and core treatment as well as the correlation approximation. The triple-zeta perturbation trial uses density fitting for SCF and orbital optimization with def2-universal-jkfit. The double-zeta trial uses conventional integrals. Their difference is a sensitivity check with two changes.

## Budget and reproduction

A budget applies to a complete affinity prediction, including both species and every geometry. Each measurement launches six or eight fresh single-threaded processes on an M1 Max. Start the timer before launch and stop after fitting. Include worker imports, integral generation, orbital calculations, independent active CI checks, Quantsim optimization, external correlation and both fits. Compile the Rust bridge once before timing. Exclude launching the supervisor and writing the report. No orbital or integral cache is shared across points. All controls and repetitions are separate budgeted calculations. The sweep as a whole takes longer than ten seconds.

The supervisor checks combined resident memory every 10 ms and terminates workers on timeout or memory overrun. Acceptance also requires elapsed time ≤10 s and the sum of the supervisor and individual process high-water marks ≤4,000,000,000 bytes. This is a conservative upper bound on simultaneous RSS and can double-count shared pages. This is a measured acceptance limit with a polling watchdog, without a kernel allocation quota. The sweep launcher and compilation are outside the job. A pilot with eight simultaneous triple-zeta seven-orbital points failed the conservative memory check at 4.52 GB. The six-point eight-orbital triple-zeta pilot hit the wall-time limit. Both are excluded. A six-point seven-orbital triple-zeta calculation fits.

Use PySCF 2.10.0, SciPy 1.15.2, NumPy 2.3.5, psutil 7.0.0 and the local Rust release build. From this directory run the single prediction or the full sweep.

```sh
MGO_METHOD=composite python mgo_budget.py aug-cc-pvdz 8
python mgo_sweep.py
python -m unittest test_mgo_budget
```

## Measurements

| Model | Basis | Active orbitals | Points per charge | Affinity (eV) | Error vs 1.622 (meV) | Wall time (s) | Sampled RSS (GB) | RSS bound (GB) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| composite | aug-cc-pvdz | 8 | 4 | 1.61195 | -10.05 | 5.34 | 2.093 | 2.201 |
| composite | aug-cc-pvdz | 8 | 4 | 1.61195 | -10.05 | 4.96 | 2.093 | 2.210 |
| composite | aug-cc-pvdz | 8 | 4 | 1.61195 | -10.05 | 4.67 | 2.087 | 2.216 |
| composite | aug-cc-pvdz | 8 | 4 narrow | 1.61191 | -10.09 | 4.74 | 2.098 | 2.216 |
| composite | def2-svpd | 8 | 4 | 1.63422 | +12.22 | 3.52 | 1.704 | 1.763 |
| nevpt | aug-cc-pvdz | 7 | 4 | 1.38181 | -240.19 | 3.10 | 1.123 | 1.162 |
| nevpt | aug-cc-pvdz | 8 | 4 | 1.33297 | -289.03 | 5.20 | 1.268 | 1.449 |
| nevpt | aug-cc-pvdz | 7 | 3 | 1.37929 | -242.71 | 2.81 | 0.833 | 0.872 |
| nevpt | aug-cc-pvtz | 7 | 3 | 1.38492 | -237.08 | 7.97 | 2.598 | 3.406 |

**What the agreement means.** The first three rows repeat the same calculation. Their affinity is 10.05 meV below the 2000 result, essentially at the lower edge of its reported ±10 meV interval, and 18.05 meV below the 2001 average. With aug-cc-pVDZ the composite electronic affinity is 1.60830 eV, the harmonic correction is +0.00364 eV and the vertical electronic detachment energy is 1.62684 eV. The uncorrected canonical eight-orbital Quantsim curve gives 0.80229 eV, with the neutral minimum near the grid edge. Valence CCSD(T) alone gives 1.60716 eV. Replacing its active-space contribution with Quantsim raises the affinity by 4.79 meV. In def2-SVPD the change is from 1.62596 to 1.63422 eV, increasing the deviation from the 2000 central value. These tests establish no systematic advantage over coupled cluster alone. Across 68 point solves the maximum active energy difference from PySCF is 5.69 × 10⁻¹³ hartree, the largest residual is 1.92 × 10⁻⁷ hartree and the minimum absolute overlap exceeds 0.999999999999. The physical model dominates the error.

**Additional checks.** Narrowing the four-point grid to 1.74–1.86 Å changes the primary result by 0.043 meV. Switching the orbital basis changes it by 22.27 meV. Neither variation is a calibrated uncertainty. The aug-cc-pVDZ composite predicts bond lengths of 1.7885 Å for the neutral and 1.8346 Å for the anion. [Kim et al., Table 1](https://bpb-us-w2.wpmucdn.com/sites.brown.edu/dist/0/196/files/2020/09/119.pdf#page=6) use a neutral length of 1.749 Å from earlier spectroscopy and infer 1.794 Å for the anion by fitting spectral intensities. The predicted length increase of 0.0461 Å agrees well with the inferred 0.045 Å, while both absolute lengths are about 0.04 Å too long. Calculated harmonic frequencies are 740 and 681 cm⁻¹, respectively, versus 780 ± 40 and 670 ± 80 cm⁻¹ from that analysis. The close affinity may benefit from cancellation of errors. A useful next test would freeze the protocol before predicting a second molecule.
