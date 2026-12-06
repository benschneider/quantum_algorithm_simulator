"""Test the existing weighted Rust plan on full minimal-basis singlet sectors."""

from pathlib import Path
import tempfile
import numpy as np
from pyscf import ao2mo, fci, gto, lib, scf
from manganese_auto import Auto
from manganese_plan import HERE, save
from manganese_plan_check import prepare
from manganese_spectrum import spin_basis
from water_cycle import build


def models():
    y, z = 0.958 * np.sin(np.deg2rad(52.25)), 0.958 * np.cos(np.deg2rad(52.25))
    return [
        ("LiH", "Li 0 0 0; H 0 0 1.60", (3, 5, 7)),
        ("H2O", [("O", (0, 0, 0)), ("H", (0, y, z)), ("H", (0, -y, z))], (4, 7, 7)),
        ("HF", "H 0 0 0; F 0 0 0.92", (3, 7)),
    ]


def integrals(folder, key, atom, dims):
    mol = gto.M(atom=atom, basis="sto-3g", unit="Angstrom", verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    mf.kernel()
    assert mf.converged
    mo = mf.mo_coeff
    k = mo.shape[1]
    h = mo.T @ mf.get_hcore() @ mo
    eri = ao2mo.kernel(mol, mo)
    ne = mol.nelec
    diag = fci.direct_spin1.make_hdiag(h, eri, k, ne).ravel()
    addr, m = fci.direct_spin1.pspace(h, eri, k, ne, np=len(diag))
    assert np.array_equal(addr, np.arange(len(diag)))
    t = spin_basis(addr, k, ne)
    assert t.shape[1] == np.prod(dims)
    matrix = t.T @ m @ t
    core = mol.energy_nuc()
    np.save(folder / f"{key}.npy", np.ascontiguousarray(matrix))
    np.save(folder / f"{key}-core.npy", core)
    op = fci.direct_spin1.absorb_h1e(h, eri, k, ne, 0.5)
    return op, t, k, ne, core


def test(folder, key, atom, dims):
    op, t, k, ne, core = integrals(folder, key, atom, dims)
    auto = Auto(folder, key, "auto", dims=dims)
    masks = [int(x) for x in auto.info[2:] if x]
    shift = 0
    expected = []
    for d in dims:
        q = (d - 1).bit_length()
        expected.append(((1 << q) - 1) << shift)
        shift += q
    assert masks == expected
    p = sum(d - 1 for d in dims)
    rng = np.random.default_rng(927 + p)
    frames = np.vstack(
        [
            np.zeros(p),
            np.full(p, np.pi),
            np.full(p, np.pi / 2),
            np.full(p, -np.pi / 2),
            rng.uniform(-np.pi, np.pi, (28, p)),
        ]
    )
    rows = []
    worst_e = worst_g = 0.0
    try:
        for i, params in enumerate(frames):
            v, dv = prepare(dims, params)
            if i >= 4:
                assert np.all(v != 0)
            psi = t @ v
            hv = np.asarray(fci.direct_spin1.contract_2e(op, psi, k, ne)).ravel()
            ref = psi @ hv + core
            grad = 2 * dv @ (t.T @ hv)
            energy, g = auto.direct(params)
            energy += core
            assert g.shape == grad.shape
            assert abs(energy - ref) < 1e-10 and np.max(abs(grad - g)) < 1e-10
            worst_e = max(worst_e, abs(energy - ref))
            worst_g = max(worst_g, float(np.max(abs(grad - g))))
            for j, (r, a) in enumerate(
                zip(np.r_[ref, grad], np.r_[energy, g], strict=True)
            ):
                rows.append(
                    dict(
                        molecule=key,
                        frame=i,
                        component="energy" if j == 0 else str(j - 1),
                        angle="" if j == 0 else params[j - 1],
                        reference=r,
                        weighted=a,
                    )
                )
    finally:
        auto.close()
    return dict(
        molecule=key,
        electrons=sum(ne),
        orbitals=k,
        singlets=t.shape[1],
        groups="+".join(str(m.bit_count()) for m in masks),
        parameters=p,
        frames=len(frames),
        max_energy_Eh=worst_e,
        max_gradient_Eh_rad=worst_g,
    ), rows


if __name__ == "__main__":
    lib.num_threads(1)
    summary = []
    values = []
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        build(path, HERE / "manganese_plan.rs", rustc_args=("--crate-type=cdylib",))
        for args in models():
            s, r = test(path, *args)
            summary.append(s)
            values.extend(r)
    save(HERE / "element_transfer.csv", summary)
    save(HERE / "element_transfer_values.csv", values)
