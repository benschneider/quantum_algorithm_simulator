"""Independent reference for the Rust editor's neutral H6 active-space circuits."""

import argparse

from pyscf import fci, gto, lib, mcscf, scf


GEOMETRIES = {
    "chain": [(i, 0) for i in range(6)],
    "displayed": [
        (-0.37, 0), (0.37, 0), (-1.47, -0.23),
        (-0.77, -0.60), (-0.10, -0.54), (0.43, -0.25),
    ],
}


def reference(name, points):
    mol = gto.M(
        atom=[("H", (x, y, 0)) for x, y in points],
        unit="Angstrom", basis="sto-3g", charge=0, spin=0, verbose=0,
    )
    mf = scf.RHF(mol).run(conv_tol=1e-13, conv_tol_grad=1e-10)
    assert mf.converged
    full = fci.FCI(mf)
    full.conv_tol = 1e-13
    fci_energy, _ = full.kernel()
    assert full.converged
    for size in range(2, len(points) + 1, 2):
        cas = mcscf.CASCI(mf, size, (size // 2, size // 2))
        cas.fcisolver.conv_tol = 1e-13
        cas.kernel()
        assert cas.converged
        spin_squared, _ = cas.fcisolver.spin_square(cas.ci, size, cas.nelecas)
        assert abs(spin_squared) < 1e-8
        if size == len(points):
            assert abs(cas.e_tot - fci_energy) < 1e-10
        print(
            f"{name},{size},{size},{mol.energy_nuc():.12f},{mf.e_tot:.12f},"
            f"{cas.e_tot:.12f},{fci_energy:.12f},{spin_squared:.9f}"
        )


if __name__ == "__main__":
    lib.num_threads(1)
    print("geometry,electrons,orbitals,nuclear_Eh,RHF_Eh,CASCI_Eh,FCI_Eh,S_squared")
    parser = argparse.ArgumentParser()
    parser.add_argument("--fragments", action="store_true", help="Compare a chain with three H2 pairs")
    if parser.parse_args().fragments:
        bond = 0.7414
        reference("isolated_pair", [(0, 0), (bond, 0)])
        for short, gap in [(1., 1.), (bond, (5. - 3. * bond) / 2.), (bond, 2.), (bond, 4.), (bond, 8.)]:
            points = [(p * (short + gap) + i * short, 0) for p in range(3) for i in range(2)]
            reference(f"alternating_{short:.4f}_{gap:.4f}", points)
    else:
        for label, positions in GEOMETRIES.items():
            reference(label, positions)
