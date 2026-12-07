"""Write full-CI wavefunctions and Hamiltonians for the H6 preparation screen.

Usage: python h6_screen_inputs.py OUTPUT_DIRECTORY
Each text file holds its geometry label, total energy, 400 real coefficients
(alpha varies fastest), then the total 400-by-400 Hamiltonian in row order.
"""

import argparse
from pathlib import Path

import numpy as np
from pyscf import ao2mo, fci, gto, lib, scf
from pyscf.fci import cistring, direct_spin1

from h6_active_reference import GEOMETRIES


def write_fixture(output, label, points):
    mol = gto.M(
        atom=[("H", (x, y, 0.0)) for x, y in points],
        unit="Angstrom", basis="sto-3g", charge=0, spin=0, verbose=0,
    )
    mf = scf.RHF(mol).run(conv_tol=1e-13, conv_tol_grad=1e-10)
    assert mf.converged
    solver = fci.FCI(mf)
    solver.conv_tol = 1e-13
    energy, ci = solver.kernel()
    assert solver.converged

    norb = mf.mo_coeff.shape[1]
    masks = [i for i in range(1 << norb) if i.bit_count() == 3]
    nspin = len(masks)
    assert np.array_equal(cistring.addrs2str(norb, 3, np.arange(nspin)), masks)
    assert ci.shape == (nspin, nspin) == (20, 20)
    # PySCF indexes [alpha, beta]. Quantsim lists its alpha masks inside beta.
    pyscf_indices = np.arange(ci.size).reshape(ci.shape).T.ravel()
    vector = np.asarray(ci).T.ravel().copy()
    if vector[np.argmax(abs(vector))] < 0.0:
        vector *= -1

    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    eri = ao2mo.kernel(mol, mf.mo_coeff)
    addresses, matrix = direct_spin1.pspace(h1, eri, norb, mol.nelec, np=ci.size)
    assert np.array_equal(addresses, np.arange(ci.size))
    matrix = matrix[np.ix_(pyscf_indices, pyscf_indices)]
    matrix[np.diag_indices_from(matrix)] += mol.energy_nuc()
    assert abs(np.linalg.norm(vector) - 1) < 1e-12
    assert abs(matrix[0, 0] - mf.e_tot) < 1e-12
    assert np.max(abs(matrix - matrix.T)) < 1e-12
    residual = np.linalg.norm(matrix @ vector - energy * vector)
    assert residual < 1e-9, residual

    with (output / f"{label}.txt").open("w") as f:
        f.write(f"{label}\n{energy:.17g}\n")
        np.savetxt(f, vector[None, :], fmt="%.17g")
        np.savetxt(f, matrix, fmt="%.17g")
    print(f"{label}: E={energy:.12f} Eh, residual={residual:.3g} Eh")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    lib.num_threads(1)
    for geometry, points in GEOMETRIES.items():
        write_fixture(args.output, "planar" if geometry == "displayed" else geometry, points)
