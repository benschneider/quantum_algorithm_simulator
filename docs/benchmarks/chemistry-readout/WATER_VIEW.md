# Stretching one bond in water

Move the outlined hydrogen along its bond. The other O–H distance stays at
0.958 Å and the angle stays at 104.5°. The Hamiltonian updates with the
geometry. After a scan, dragging selects the nearest computed point.

## Reading the plot

The energy plot sets zero at the lowest sampled energy and shows differences
in electronvolts. The number below it is the total energy in hartree (Eh),
including nuclear repulsion. Force is the negative slope along the moving
bond. A positive value pushes H away from O. A negative value pulls it back.
The lowest sampled energy need not coincide exactly with zero force.

## From the geometry to five gates

1. Rust computes the molecular integrals in the minimal STO-3G basis with
   `rustint-qc` and finds restricted Hartree–Fock orbitals for ten electrons.
2. Project the moving H's 1s orbital onto the occupied and unoccupied spaces.
   Normalize both projections to obtain the two active orbitals. Eight
   electrons stay in four doubly occupied orbitals at each geometry.
3. Each qubit selects one of two orbitals for an electron of a given spin.
   The four configurations form a 4 × 4 Hamiltonian. The physical inspector
   shows contributions in the initial Hartree–Fock state. The qubit inspector
   gives the Pauli coefficients for the same matrix.
4. Classical diagonalization finds the lowest singlet in this active space.
   Three Ry gates and two CX gates prepare it in Quantsim. Each step displays
   its own amplitudes and energy. The plot uses the final circuit expectation
   without shot noise. Export transfers the preparation and current step.
5. The scan uses 25 distances from 0.780 to 1.380 Å and includes the starting
   and selected distances. Force uses a central difference with independently
   recomputed geometries 0.001 Å to either side.

This is a constrained cut through an approximate electronic energy surface.
The minimum depends on the basis, active space and fixed geometry. Agreement
with another implementation tests the calculation within those assumptions.
Experimental bond lengths and vibrational frequencies require further validation.

## Reproducing the numerical check

Run `cargo test --locked -p quantsim_ui molecule`. The reference values come
from the optional [PySCF script](water_view_reference.py) using CASCI with
the same projected orbitals. Python is only used to regenerate the reference.

| O–H (Å) | PySCF energy (Eh) | Projected force (eV/Å) |
|---:|---:|---:|
| 0.780 | −74.89504489 | +25.724037 |
| 0.958 | −74.97634258 | +3.052365 |
| 1.073 | −74.97519001 | −2.889858 |
| 1.380 | −74.91317685 | −6.187172 |

At these four distances the test requires both initial and final energies
within 10⁻⁸ Eh and forces within 2 × 10⁻⁵ eV/Å of the reference at the
same difference step. It also reconstructs the matrix from Pauli operators
and checks the prepared state's eigenvector residual. A separate full scan
test checks geometry selection and stepping.

## Desktop and browser checks

On 2026-12-06, pointer input in the macOS app and Chrome exercised dragging,
Hamiltonian inspection, scanning, point selection, stepping and editor
transfer. Chrome ran the lesson with the network disabled after loading.
At 1.130 Å both displayed −74.967314 Eh and −4.515 eV/Å. The fifth gate
reproduced the selected energy. All 158 UI crate tests passed, as did
library Clippy and the release WebAssembly build.

[Desktop](water-viewport/desktop.png) ·
[Hamiltonian](water-viewport/hamiltonian.png) ·
[Energy](water-viewport/energy.png) ·
[Force](water-viewport/force.png)
