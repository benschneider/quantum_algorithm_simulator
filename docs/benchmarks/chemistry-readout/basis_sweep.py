"""Full two-electron singlet CI for the clamped-nuclei H2 stretch."""

import argparse
import csv
from pathlib import Path

import numpy as np
from pyscf import gto, lib, scf

from bo_stretch_reference import CURVE, interpolate
from energy_accuracy import fci_total

HERE = Path(__file__).resolve().parent
BASIS = ("sto-6g", "cc-pvdz", "cc-pvtz", "cc-pvqz", "cc-pv5z", "cc-pv6z")
DISTANCES = (0.75, 1.50)


def solve(distance, basis):
    orbital_basis = (
        {"H": gto.basis.load(str(HERE / "cc-pV6Z-H.nw"), "H")}
        if basis == "cc-pv6z"
        else basis
    )
    mol = gto.M(
        atom=[("H", (0, 0, 0)), ("H", (0, 0, distance))],
        unit="Angstrom",
        basis=orbital_basis,
        max_memory=600,
        verbose=0,
    )
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    assert mf.converged and mol.nelec == (1, 1)
    mo = mf.mo_coeff
    n = len(mf.mo_energy)
    one = mo.T @ mf.get_hcore() @ mo

    def apply(v, *, check=False):
        # In an orthonormal orbital basis, C[i,j] has one alpha electron in i
        # and one beta in j. The singlet has symmetric C. Coulomb repulsion
        # acts as sum_kl (ik|jl) C[k,l], PySCF's exchange-index contraction.
        coeff = v.reshape(n, n)
        dm = mo @ coeff @ mo.T
        if check:
            # Independent full AO-direct residual, without density symmetry.
            _, k = scf.hf.get_jk(mol, dm, hermi=0, with_j=False)
        else:
            k = mf.get_k(dm=dm, hermi=1)
        return (one @ coeff + coeff @ one + mo.T @ k @ mo).ravel()

    guess = np.zeros((n, n))
    guess[0, 0] = 1
    diagonal = np.add.outer(mf.mo_energy, mf.mo_energy).ravel()
    converged, values, vectors = lib.davidson1(
        lambda vs: [apply(v) for v in vs],
        [guess.ravel()],
        diagonal,
        tol=1e-13,
        tol_residual=3e-10,
        lindep=1e-24,
        max_space=25,
        max_cycle=100,
        verbose=0,
    )
    v = vectors[0]
    assert np.all(converged) and abs(np.linalg.norm(v) - 1) < 1e-11
    assert np.linalg.norm(v.reshape(n, n) - v.reshape(n, n).T) < 1e-9
    residual = np.linalg.norm(apply(v, check=True) - values[0] * v)
    total = values[0] + mol.energy_nuc()
    assert residual < 1e-8
    if n <= 28:
        reference, reference_residual = fci_total(distance, basis)
        assert abs(total - reference) < 1e-10 and reference_residual < 1e-8
    return n, total, residual


def sweep(output):
    refs = [interpolate(r / lib.param.BOHR, 8, CURVE) for r in DISTANCES]
    previous = None
    with output.open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            "basis spatial_orbitals E_0.75_Eh E_1.50_Eh stretch_Eh adjacent_change_mEh E_0.75_minus_BO_mEh E_1.50_minus_BO_mEh stretch_minus_BO_mEh residual_0.75_Eh residual_1.50_Eh".split()
        )
        for basis in BASIS:
            (n, e1, r1), (_, e2, r2) = [solve(r, basis) for r in DISTANCES]
            gap = e2 - e1
            row = [
                basis,
                n,
                f"{e1:.12f}",
                f"{e2:.12f}",
                f"{gap:.12f}",
                "" if previous is None else f"{(gap - previous) * 1000:.8f}",
                f"{(e1 - refs[0]) * 1000:.8f}",
                f"{(e2 - refs[1]) * 1000:.8f}",
                f"{(gap - (refs[1] - refs[0])) * 1000:.8f}",
                f"{r1:.5e}",
                f"{r2:.5e}",
            ]
            writer.writerow(row)
            file.flush()
            print(*row, flush=True)
            previous = gap


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    sweep(parser.parse_args().output)
