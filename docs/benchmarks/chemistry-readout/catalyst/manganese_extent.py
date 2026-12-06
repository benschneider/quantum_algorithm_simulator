"""Nested valence CI and all-external-orbital perturbation for MnO2 detachment."""

import sys
from pathlib import Path
import resource
import time
import numpy as np
from pyscf import gto, scf, mcscf, fci, mrpt, lib
from manganese_spectrum import orbitals


def prep(folder, b):
    mf, labels = orbitals(b, "anion")
    np.savez(
        folder / f"val-{b}.npz",
        mol=mf.mol.dumps(),
        original=mf.mo_coeff,
        occ=mf.mo_occ,
        eps=mf.mo_energy,
        labels=labels,
    )


def setup(folder, b, k, name):
    z = np.load(folder / f"val-{b}.npz")
    mol = gto.loads(str(z["mol"]))
    orig = z["original"]
    ref = mol.copy()
    ref.basis = "minao"
    ref.symmetry = False
    ref.build(False, False)
    ix = ref.search_ao_label(["Mn 3d", "O 2p"])
    assert len(ix) == 11
    s = gto.intor_cross("int1e_ovlp", ref, mol)[ix] @ orig
    w = s.T @ np.linalg.solve(ref.intor("int1e_ovlp")[np.ix_(ix, ix)], s)
    # Rotate only within the same irrep and occupancy class. Keep open shells unchanged.
    lab = np.array([v[-2:] for v in z["labels"]])
    mo = orig.copy()
    score = w.diagonal().copy()
    for occ in () if k == 23 else (0, 2):
        for ir in np.unique(lab):
            idx = np.where((z["occ"] == occ) & (lab == ir))[0]
            e, u = np.linalg.eigh(w[np.ix_(idx, idx)])
            mo[:, idx] = orig[:, idx] @ u
            score[idx] = e

    def top(occ, n):
        idx = np.where(z["occ"] == occ)[0]
        return list(idx[np.argsort(-score[idx])[:n]])

    pairs = 19 if k == 23 else 6
    idx = top(2, pairs) + list(np.where(z["occ"] == 1)[0]) + top(0, k - pairs - 4)
    assert len(idx) == k
    # Original MOs may interleave occupied/virtual. Put frozen pairs first.
    core = [i for i in np.where(z["occ"] == 2)[0] if i not in idx]
    rest = [i for i in range(len(lab)) if i not in idx + core]
    assert len(core) == 19 - pairs
    mol.charge = -int(name == "anion")
    mol.spin = 4 if name == "anion" else 3
    mf = scf.ROHF(mol)
    mf.mo_coeff = mo[:, core + idx + rest]
    mf.mo_occ = z["occ"][core + idx + rest].copy()
    if name != "anion":
        hole = list(z["labels"]).index("2A2" if name == "B1" else "11A1")
        mf.mo_occ[len(core) + idx.index(hole)] -= 1
    cas = mcscf.CASCI(mf, k, (pairs + 4 - int(name != "anion"), pairs))
    cas.verbose = 0
    cas.canonicalization = False
    cas.wfnsym = "B2" if name == "anion" else name
    cas.fix_spin_(shift=0.15, ss=mol.spin * (mol.spin + 2) / 4)
    sol = cas.fcisolver
    sol.pspace_size = 0
    sol.davidson_only = True
    sol.conv_tol = 1e-9
    sol.max_cycle = 200
    sol.max_space = 24 if k >= 15 else 40
    sol.lindep = 1e-18
    return cas, lab[idx], float(score[idx].sum())


def run(folder, b, k, name, mode):
    start = time.perf_counter()
    cas, labels, score = setup(folder, b, k, name)
    e = cas.kernel()[0]
    spin = fci.spin_op.spin_square0(cas.ci, k, cas.nelecas)[0]
    s = cas.mol.spin
    print("spin", spin, cas.fcisolver.converged, flush=True, file=sys.stderr)
    assert abs(spin - s * (s + 2) / 4) < 1e-7 and cas.fcisolver.converged
    print("CI", e, flush=True, file=sys.stderr)
    from convergence import angles
    from variational import Tree

    tree = Tree(folder / "worker")
    addr = np.hstack(cas.fcisolver.sym_allowed_idx)
    x = np.asarray(cas.ci).ravel()[addr]
    y = tree.state(angles(x))
    err = np.linalg.norm(y[: len(x)] - x) + np.linalg.norm(y[len(x) :])
    assert err < 1e-10
    out = np.zeros_like(cas.ci)
    out.ravel()[addr] = y[: len(x)]
    cas.ci = out
    h, ecore = cas.get_h1eff()
    op = fci.direct_spin1.absorb_h1e(h, cas.get_h2eff(), k, cas.nelecas, 0.5)
    hv = cas.fcisolver.undo_fix_spin().contract_2e(op, out, k, cas.nelecas)
    energy = ecore + np.vdot(out, hv)
    residual = np.linalg.norm(np.asarray(hv) - (energy - ecore) * np.asarray(out))
    assert abs(energy - e) < 1e-7 and residual < 2e-4
    corr = ""
    if mode == "pt":
        corr = mrpt.NEVPT(cas).kernel()
    print(
        b,
        k,
        name,
        mode,
        cas.mol.nao,
        score,
        e,
        corr,
        spin,
        time.perf_counter() - start,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        / (2**20 if sys.platform == "darwin" else 1024),
        len(x),
        err,
        energy - e,
        residual,
        sep=",",
        flush=True,
    )


if __name__ == "__main__":
    lib.num_threads(1)
    folder, b = Path(sys.argv[1]), sys.argv[2]
    if b == "build":
        from convergence import bridge

        bridge(folder)
    elif len(sys.argv) == 3:
        prep(folder, b)
    else:
        run(folder, b, int(sys.argv[3]), sys.argv[4], sys.argv[5])
