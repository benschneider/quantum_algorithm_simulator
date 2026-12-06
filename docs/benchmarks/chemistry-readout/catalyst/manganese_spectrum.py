"""Vertical detachment from bent gas-phase MnO2(-), two quartet channels."""

import csv
import sys
from pathlib import Path
import tempfile

import numpy as np
from pyscf import dft, fci, gto, lib, mcscf, symm
from scipy.linalg import eigh, null_space
from scipy.optimize import minimize
from convergence import bridge

STATES = {"anion": (None, 4, 3), "B1": ("A2", 3, 2), "B2": ("A1", 3, 3)}
BASIS = ("def2-svpd", "def2-tzvpd")
SPACES = [6, 8, 9]
ACTIVE = ("10A1", "11A1", "2A2", "4B1", "6B2", "7B2", "1A2", "3B1", "9A1")


def orbitals(basis, name):
    hole, spin, _ = STATES[name]
    a = np.deg2rad(126.3 / 2)
    y, z = 1.663 * np.sin(a), 1.663 * np.cos(a)
    mol = gto.M(
        atom=[("Mn", (0, 0, 0)), ("O", (0, y, z)), ("O", (0, -y, z))],
        charge=-int(hole is None),
        spin=spin,
        basis=basis,
        symmetry="C2v",
        verbose=0,
    )
    mf = dft.ROKS(mol).density_fit()
    mf.xc = "GGA_X_B88,GGA_C_PW91"
    occ = {"A1": (11, 9), "A2": (2, 1), "B1": (4, 3), "B2": (6, 6)}
    if hole:
        n, m = occ[hole]
        occ[hole] = (n - 1, m)
    mf.irrep_nelec = occ
    mf.conv_tol = 1e-10
    mf.max_cycle = 100
    mf.kernel()
    if not mf.converged:
        mf = mf.newton()
        mf.kernel()
    assert mf.converged and mf.get_irrep_nelec() == occ
    names = symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, mf.mo_coeff)
    label = []
    for i, s in enumerate(names):
        label.append(str(np.count_nonzero(names[: i + 1] == s)) + s)
    print(basis, name, "SCF", mf.e_tot, flush=True, file=sys.stderr)
    return mf, label


def cache(folder):
    lib.num_threads(1)
    for basis in BASIS:
        for name in STATES:
            mf, labels = orbitals(basis, name)
            for size in SPACES:
                idx = [labels.index(s) for s in ACTIVE[:size]]
                core = [i for i, v in enumerate(mf.mo_occ) if v == 2 and i not in idx]
                assert all(i in idx for i, v in enumerate(mf.mo_occ) if v == 1)
                rest = [i for i in range(len(labels)) if i not in idx + core]
                nelec = np.array(mf.mol.nelec) - len(core)
                # Use conventional Coulomb integrals for the wavefunction Hamiltonian.
                cas = mcscf.CASCI(mf.undo_df(), size, tuple(nelec))
                mo = mf.mo_coeff[:, core + idx + rest]
                h, ecore = cas.get_h1eff(mo)
                eri = cas.get_h2eff(mo)
                np.savez(
                    folder / f"{basis}-{name}-{size}.npz",
                    h=h,
                    eri=eri,
                    core=ecore,
                    nelec=nelec,
                    scf=mf.e_tot,
                )


def block(size, sym, h, eri, nelec):
    # C2v irrep products are XORs. Doubly occupied frozen orbitals cancel.
    labels = [{"A1": 0, "A2": 1, "B1": 2, "B2": 3}[s[-2:]] for s in ACTIVE[:size]]

    def irreps(k):
        occ = fci.cistring.make_strings(range(size), k)
        result = np.zeros(len(occ), dtype=int)
        for i, lbl in enumerate(labels):
            result ^= lbl * ((occ >> i) & 1)
        return result

    target = (irreps(nelec[0])[:, None] ^ irreps(nelec[1])[None, :]).ravel() == sym
    diag = fci.direct_spin1.make_hdiag(h, eri, size, nelec).ravel()
    selected = np.where(target, diag, np.inf)
    addr, m = fci.direct_spin1.pspace(
        h, eri, size, nelec, hdiag=selected, np=int(target.sum())
    )
    assert np.array_equal(np.sort(addr), np.flatnonzero(target))
    order = np.argsort(diag[addr], kind="stable")
    na, nb = nelec
    high = (
        0
        if na >= size or nb == 0
        else np.count_nonzero(
            (irreps(na + 1)[:, None] ^ irreps(nb - 1)[None, :]) == sym
        )
    )
    return addr[order], m[np.ix_(order, order)], len(diag), int(target.sum()) - high


def spin_basis(addr, size, nelec):
    # In fixed Ms=S the target spin states are the kernel of S+.
    # S+ preserves the double and single occupancy sets.
    na, nb = nelec
    alpha, beta = [fci.cistring.make_strings(range(size), n) for n in nelec]
    parts = {}
    for i, index in enumerate(addr):
        a = int(alpha[index // len(beta)])
        b = int(beta[index % len(beta)])
        parts.setdefault((a & b, a | b), []).append((i, a, b))
    t = np.zeros((len(addr), len(addr)))
    col = 0
    for entries in parts.values():
        raised = {}
        for j, (_, a, b) in enumerate(entries):
            for k in range(size):
                bit = 1 << k
                if b & bit and not a & bit:
                    key = (a | bit, b ^ bit)
                    sign = (-1) ** (na + ((a ^ b) & (bit - 1)).bit_count())
                    raised.setdefault(key, np.zeros(len(entries)))[j] = sign
        u = (
            null_space(np.array(list(raised.values())))
            if raised
            else np.eye(len(entries))
        )
        t[[i for i, _, _ in entries], col : col + u.shape[1]] = u
        col += u.shape[1]
    t = t[:, :col]
    probe = np.zeros(len(alpha) * len(beta))
    probe[addr] = t @ np.random.default_rng(81).normal(size=col)
    spin = (na - nb) / 2
    diff = (
        fci.spin_op.contract_ss(probe, size, nelec).ravel() - spin * (spin + 1) * probe
    )
    assert np.linalg.norm(diff) < 1e-11 * np.linalg.norm(probe)
    return t


def minimize_tree(tree, m):
    # Full real state in the symmetry block. Balanced coordinates around
    # the lowest diagonal determinant. Never use the reference eigenvector.
    d = len(m)
    n = 1 << (d - 1).bit_length()
    shifted = m - np.eye(d) * m[0, 0]
    scale = 2.0 ** (0.5 * np.floor(np.log2(np.arange(1, n))))

    def state(z):
        a = np.pi / 2 + scale * z
        return a, tree.mix(tree.state(a))

    def objective(z):
        a, x = state(z)
        hx = x.copy()  # uncoupled padding at +1 hartree
        hx[:d] = shifted @ x[:d]
        norm = x @ x
        e = x @ hx / norm
        w = tree.mix(2 * (hx - e * x) / norm)
        return e, scale * tree.grad(a, w)

    result = minimize(
        objective,
        np.zeros(n - 1),
        jac=True,
        method="L-BFGS-B",
        options=dict(ftol=1e-15, gtol=1e-10, maxiter=600, maxls=30),
    )
    _, x = state(result.x)
    pad = np.linalg.norm(x[d:])
    x = x[:d] / np.linalg.norm(x[:d])
    return x, result, pad


def solve(folder):
    lib.num_threads(1)
    out = None
    with tempfile.TemporaryDirectory() as tmp:
        tree = bridge(tmp)
        for basis in BASIS:
            for size in SPACES:
                for name, (_, spin, sym) in STATES.items():
                    own = np.load(folder / f"{basis}-{name}-{size}.npz")
                    for frame in (
                        ["relaxed"] if name == "anion" else ["relaxed", "common"]
                    ):
                        data = (
                            own
                            if frame == "relaxed"
                            else np.load(folder / f"{basis}-anion-{size}.npz")
                        )
                        h, eri = data["h"], data["eri"]
                        nelec = tuple(map(int, own["nelec"]))
                        addr, m, total, dimension = block(size, sym, h, eri, nelec)
                        t = spin_basis(addr, size, nelec)
                        assert t.shape[1] == dimension
                        m = t.T @ m @ t
                        idx = np.argsort(m.diagonal(), kind="stable")
                        m = m[np.ix_(idx, idx)]
                        t = t[:, idx]
                        x, result, pad = minimize_tree(tree, m)
                        e = x @ m @ x
                        exact = eigh(m, subset_by_index=(0, 0), eigvals_only=True)[0]
                        v = np.zeros(total)
                        v[addr] = t @ x
                        op = fci.direct_spin1.absorb_h1e(h, eri, size, nelec, 0.5)
                        hv = np.asarray(
                            fci.direct_spin1.contract_2e(op, v, size, nelec)
                        ).ravel()
                        residual = np.linalg.norm(hv - e * v)
                        s2 = fci.spin_op.spin_square0(v, size, nelec)[0]
                        assert abs(v @ hv - e) < 1e-10
                        row = dict(
                            basis=basis,
                            size=size,
                            state=name,
                            frame=frame,
                            alpha=nelec[0],
                            beta=nelec[1],
                            determinants=len(addr),
                            block=len(m),
                            qubits=(len(m) - 1).bit_length(),
                            evaluations=result.nfev,
                            iterations=result.nit,
                            optimizer_success=int(result.success),
                            padding=pad,
                            spin_squared=s2,
                            target_spin_squared=spin * (spin + 2) / 4,
                            scf_hartree=float(own["scf"]),
                            quantsim_hartree=e + float(data["core"]),
                            full_ci_hartree=exact + float(data["core"]),
                            error_hartree=e - exact,
                            residual_hartree=residual,
                        )
                        if out is None:
                            out = csv.DictWriter(
                                sys.stdout, fieldnames=row, lineterminator="\n"
                            )
                            out.writeheader()
                        out.writerow(row)


if __name__ == "__main__":
    {"cache": cache, "solve": solve}[sys.argv[1]](Path(sys.argv[2]))
