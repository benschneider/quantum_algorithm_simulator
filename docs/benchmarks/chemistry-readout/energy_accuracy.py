"""Separate error in the public H₂ energy, published coefficients and orbital basis."""

import csv
from decimal import Decimal, localcontext

import numpy as np
from pyscf import ao2mo, fci, gto, scf


def fci_total(distance, basis):
    mol = gto.M(
        atom=[("H", (0, 0, 0)), ("H", (0, 0, float(distance)))],
        unit="Angstrom",
        basis=basis,
        verbose=0,
    )
    mf = scf.RHF(mol).run(conv_tol=1e-13)
    solver = fci.FCI(mf)
    solver.conv_tol = 1e-14
    # H₂ has one electron of each spin. Include the full determinant space.
    solver.pspace_size = mol.nao_nr() ** 2
    total, ci = solver.kernel()
    assert mf.converged and solver.converged
    orbitals = mf.mo_coeff
    h1 = orbitals.T @ mf.get_hcore() @ orbitals
    h2 = ao2mo.kernel(mol, orbitals)
    n = orbitals.shape[1]
    h = solver.absorb_h1e(h1, h2, n, mol.nelec, 0.5)
    residual = solver.contract_2e(h, ci, n, mol.nelec) - (total - mol.energy_nuc()) * ci
    return total, np.linalg.norm(residual)


def audit(sources, outputs, dest):
    with dest.open("w", newline="") as file, localcontext() as ctx:
        ctx.prec = 80
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            "angstrom route analytic_ground_Eh mps_abs_error_Eh public_abs_error_Eh public_residual_Eh sto6g_fci_Eh sto6g_residual_Eh ccpvtz_fci_Eh ccpvtz_residual_Eh tabulation_shift_Eh basis_shift_Eh".split()
        )
        for src, row in zip(sources, csv.reader(outputs), strict=True):
            i, z0, z1, zz, xx, yy = (
                Decimal(src[k]) for k in ("I", "Z0", "Z1", "Z0Z1", "X0X1", "Y0Y1")
            )
            # Build the two parity blocks directly from the published decimals.
            cross = xx + yy
            ground = i - zz - ((z1 - z0) ** 2 + cross**2).sqrt()
            even_low = i + zz - ((z1 + z0) ** 2 + (xx - yy) ** 2).sqrt()
            assert ground < even_low
            values = [Decimal.from_float(float(x)) for x in row[11:]]
            assert all(values[j] == 0 for j in (0, 1, 3, 5, 6, 7))
            x, y = values[2], values[4]
            norm = x * x + y * y
            assert abs(norm - 1) < Decimal("1e-12")
            hx = (i - zz - z0 + z1) * x + cross * y
            hy = cross * x + (i - zz + z0 - z1) * y
            public_energy = (x * hx + y * hy) / norm
            public_residual = (
                ((hx - public_energy * x) ** 2 + (hy - public_energy * y) ** 2) / norm
            ).sqrt()
            mps_error = abs(Decimal.from_float(float(row[3])) - ground)
            public_error = public_energy - ground
            assert 0 <= public_error < Decimal("1e-12") and mps_error < Decimal("1e-12")
            minimal, minimal_residual = fci_total(src["distance_angstrom"], "sto-6g")
            larger, larger_residual = fci_total(src["distance_angstrom"], "cc-pvtz")
            assert (
                abs(minimal - float(ground)) < 0.0003
                and max(minimal_residual, larger_residual) < 1e-9
            )
            writer.writerow(
                [
                    src["distance_angstrom"],
                    row[4],
                    f"{ground:.25f}",
                    f"{mps_error:.8e}",
                    f"{public_error:.8e}",
                    f"{public_residual:.8e}",
                    f"{minimal:.15f}",
                    f"{minimal_residual:.8e}",
                    f"{larger:.15f}",
                    f"{larger_residual:.8e}",
                    f"{minimal - float(ground):.10e}",
                    f"{larger - minimal:.10e}",
                ]
            )
