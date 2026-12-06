"""Optional independent reference for the Rust water lesson, PySCF 2.10."""

import numpy as np
from pyscf import gto, scf, mcscf, lib
from scipy.linalg import null_space

lib.num_threads(1)


def calc(r):
    angle = np.deg2rad(104.5)
    mol = gto.M(
        atom=[
            ("O", (0, 0, 0)),
            ("H", (0, 0, 0.958)),
            ("H", (r * np.sin(angle), 0, r * np.cos(angle))),
        ],
        basis="sto-3g",
        verbose=0,
    )
    mf = scf.RHF(mol).run(conv_tol=1e-12, conv_tol_grad=1e-8)
    assert mf.converged
    c = mf.mo_coeff
    proj = c.T @ mf.get_ovlp()[:, 6]
    a, b = proj[:5], proj[5:]
    a /= np.linalg.norm(a)
    b /= np.linalg.norm(b)
    occ, virt = c[:, :5], c[:, 5:]
    mo = np.column_stack(
        [occ @ null_space(a[None, :]), occ @ a, virt @ b, virt @ null_space(b[None, :])]
    )
    ca = mcscf.CASCI(mf, 2, 2)
    ca.canonicalization = False
    ca.kernel(mo)
    return mf.e_tot, ca.e_tot


if __name__ == "__main__":
    for r in (0.78, 0.958, 1.073, 1.38):
        h, e = calc(r)
        f = [
            27.211386246 * (calc(r - d)[1] - calc(r + d)[1]) / (2 * d)
            for d in (0.001, 0.0005)
        ]
        print(r, h, e, *f)
