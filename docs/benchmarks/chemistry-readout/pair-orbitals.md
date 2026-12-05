# Orbital accuracy in the H₂ stretch

December 4, 2026. We tested whether a Quantsim circuit could represent the H₂ ground state at 0.75 and 1.50 Å once the molecular Hamiltonian supplied all 60 spatial orbitals of cc-pVQZ. One update of the trial orbitals brought **both endpoint energies and their difference within 1.6 mEh of full configuration interaction at 12 retained pairs**. Using the published clamped-nuclei curve as the reference raised the first passing tested budget to **16 pairs**. That circuit needed four qubits to encode the pair index. The orbital selection and Hamiltonian contraction used classical arrays spanning the full two-electron space. [All 126 circuit evaluations](pair-orbitals.csv) · [Basis convergence](basis-sweep.md)

| Pairs retained | Qubits | Orbital correction steps | Error at 0.75 Å, mEh | Error at 1.50 Å, mEh | Stretch error, mEh |
|---:|---:|---:|---:|---:|---:|
| 8 | 3 | 1 | +2.661 | +1.164 | −1.497 |
| 12 | 4 | 0 | +1.722 | +3.917 | +2.196 |
| 12 | 4 | 1 | +1.451 | +0.700 | −0.751 |
| 16 | 4 | 1 | +0.843 | +0.470 | −0.373 |
| 24 | 5 | 2 | +0.406 | +0.150 | −0.256 |
| 60 | 6 | 0 | +0.256 | +3.348 | +3.092 |
| 60 | 6 | 4 | <0.000002 | +0.000119 | +0.000118 |

Each entry measures the normalized circuit energy relative to the full cc-pVQZ solution of the same Hamiltonian. The two full-space totals are −1.173753497019 and −1.067510181283 Eh. Their independently evaluated PySCF eigenvector residuals are below 9 × 10⁻¹³ Eh. Against the interpolated clamped-nuclei reference, the finite basis itself contributes approximately +0.675 and +0.734 mEh at the two distances. The 16-pair, one-update circuit then has errors of +1.518 and +1.204 mEh and a stretch error of −0.314 mEh. A small stretch error can occur while either endpoint is still outside tolerance. [Reference curve interpolation](bo_stretch_reference.py)

## What the experiment isolates

1. The real singlet coefficient matrix has one spatial index for each electron and is symmetric. In a suitable orbital basis it is diagonal, so the state can be represented by amplitudes for doubly occupied orbitals. As a diagnostic we used eigenvectors of the full-CI coefficient matrix to supply these natural orbitals. Keeping all 60 reproduced the full-space energy. Keeping all 60 pairs in the original Hartree–Fock orbitals left errors of 20.835 and 27.910 mEh. The choice of orbitals matters even at the same circuit width. [Löwdin and Shull](https://doi.org/10.1103/PhysRev.101.1730)
2. The trial reported in the table uses only restricted Hartree–Fock integrals, orbital energies and its own trial state. First-order double-excitation coefficients provide starting orbitals. We retain the leading orbitals by coefficient magnitude and diagonalize the projected pair Hamiltonian. To update the orbitals we form the full residual `r = Hc − Ec`, apply a diagonal correction `c + r/(E − diag(H))`, symmetrize, choose the next orbitals and solve the small pair Hamiltonian again. Individual steps can raise the energy at a fixed cutoff. The CSV retains each step. No full-CI eigenvector enters these updates.
3. The classical projected solve supplies signed coefficients. A binary pair-index circuit prepares them with uniformly controlled Ry gates decomposed into Ry and CX. The public Quantsim amplitude API reads all addresses, including padding. We compute the energy from the returned state and the projected Hamiltonian. Across the 126 circuits the largest amplitude-component error was 1.46 × 10⁻⁷, the largest padding probability was 1.40 × 10⁻²¹, and the largest public-versus-projected energy difference was below 4 × 10⁻¹⁴ Eh. A variational ground-state energy is stationary with respect to small state errors, so individual amplitudes need their own accuracy measure.

These measurements favor work on generating and refining the orbital subspace and applying the molecular Hamiltonian. The benchmark uses full molecular integrals and full-space residuals, and a classical eigensolver fits the coefficients. Its small qubit count measures state representation. Extending this construction to general electron counts would require additional configurations and a different validation. [Benchmark source](pair_orbitals.py)

## Replay

Use PySCF 2.10.0, NumPy, SciPy and the native indexed-amplitude benchmark worker. From the repository root:

```sh
python3 docs/benchmarks/cut-rank-tree/wide-public/bench.py --build /tmp/h2-pair-worker
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 docs/benchmarks/chemistry-readout/pair_orbitals.py /tmp/h2-pair-worker/worker /tmp/h2-pair-orbitals.csv
```
