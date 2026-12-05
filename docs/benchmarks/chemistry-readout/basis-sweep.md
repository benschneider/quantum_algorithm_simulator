# H₂ stretch versus orbital basis

December 4, 2026. We calculated the energy required to stretch neutral, singlet H₂ from 0.75 Å to 1.50 Å, holding the nuclei fixed at each endpoint. The target is 1.6 millihartree (mEh), the chemical-accuracy tolerance used in the earlier H₂ benchmark. Each total energy includes the proton–proton repulsion. [Initial Quantsim comparison](README.md) · [Energy and residual data](basis-sweep.csv)

STO-6G is the original minimal-basis control. The cc-pVXZ rows form the correlation-consistent basis ladder. The first tested basis within the target for this **stretch energy** was cc-pVTZ. Its error against the independent Born–Oppenheimer curve was 0.0512 mEh. The first successive change below the target occurred when moving from cc-pVTZ to cc-pVQZ, 0.1105 mEh. Enlarging to cc-pV5Z changed the result by a further 0.0164 mEh, and the 5Z→6Z change was 0.0279 mEh. The triple-zeta stretch was 0.0662 mEh below the finest basis tested. At triple zeta the individual total energies still missed the target by 2.127 and 2.076 mEh. Their similar positive errors canceled when subtracting them. Although both endpoint energies improve from triple to quadruple zeta, the absolute stretch error briefly increases from 0.0512 to 0.0593 mEh. Quadruple zeta was the first tested basis within 1.6 mEh for **both endpoint energies**.

| Basis | Spatial orbitals | Total at 0.75 Å (Eh) | Total at 1.50 Å (Eh) | Stretch (Eh) | Change from previous (mEh) | Stretch minus BO reference (mEh) |
|---|---:|---:|---:|---:|---:|---:|
| STO-6G | 2 | −1.14574167 | −1.00656287 | 0.13917880 | — | +32.99473 |
| cc-pVDZ | 10 | −1.16359356 | −1.06153495 | 0.10205861 | −37.12019 | −4.12545 |
| cc-pVTZ | 28 | −1.17230123 | −1.06616837 | 0.10613286 | +4.07425 | −0.05120 |
| cc-pVQZ | 60 | −1.17375350 | −1.06751018 | 0.10624332 | +0.11045 | +0.05925 |
| cc-pV5Z | 110 | −1.17417651 | −1.06794955 | 0.10622696 | −0.01635 | +0.04290 |
| cc-pV6Z | 182 | −1.17429853 | −1.06809949 | 0.10619903 | −0.02793 | +0.01497 |

![Absolute errors in the stretch and endpoint energies by orbital basis](basis-sweep.png)

The external comparison uses Pachucki’s explicitly correlated, nonrelativistic ground-state Born–Oppenheimer table. Local interpolation gives 0.106184065732 Eh for this stretch. The six- and eight-point interpolants differ by 1.52 × 10⁻⁹ Eh. This is an interpolation sensitivity check. The model excludes vibrational zero-point motion, relativity and finite nuclear mass. [Published potential](https://doi.org/10.1103/PhysRevA.82.032509) · [Interpolation and tabulated points](bo_stretch_reference.py)

## Calculation and replay

PySCF 2.10.0 supplies the molecular integrals, restricted Hartree–Fock orbitals and Davidson solver. The singlet coefficient matrix C holds the amplitude for one alpha and one beta electron in each orbital pair, including distinct orbital pairs. Each restricted Hartree–Fock solution supplies only the orbital basis and the initial closed-shell determinant. With two electrons there is no excitation-rank truncation. The one-electron action is hC + Chᵀ. The electron–electron action is Σₖₗ (ik|jl) Cₖₗ, which can be applied using PySCF's exchange integral contraction. This allows an iterative full CI calculation without assembling a dense determinant Hamiltonian. The code verifies the symmetry of C, convergence flags, normalization, and the full eigenstate residual by reapplying the Hamiltonian with a fresh AO integral contraction. All twelve SCF and CI solves converged. The largest measured full-space residual was 1.61 × 10⁻⁹ Eh. Through cc-pVTZ the driver also checked agreement against PySCF's separate determinant FCI routine within 10⁻¹⁰ Eh. [Replay script](basis_sweep.py) · [PySCF configuration interaction](https://pyscf.org/user/ci.html)

For the sextuple-zeta input, the included hydrogen basis is the spherical cc-pV6Z version 1 distributed by the Basis Set Exchange (SHA-256 `8762c55630bfdba4247b006cce530d5512ca39be31923e8ab1ba64e0789c4053`). PySCF's bundled bases provide the other rows. [Hydrogen cc-pV6Z data and provenance](https://www.basissetexchange.org/api/basis/cc-pv6z/format/nwchem/?elements=1) · [Local basis data](cc-pV6Z-H.nw)

Run from the repository root with PySCF 2.10.0 and NumPy.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 docs/benchmarks/chemistry-readout/basis_sweep.py /tmp/h2-basis-sweep.csv
```
