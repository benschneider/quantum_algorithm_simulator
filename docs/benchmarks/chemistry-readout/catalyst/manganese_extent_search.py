"""Independent Quantsim variational search in a matrix-free CI sector."""

from pathlib import Path
import sys
import time
import numpy as np
from scipy.optimize import minimize
from pyscf import fci, lib
from variational import Tree
from manganese_extent import setup


def run(folder, basis, k, name):
    start = time.perf_counter()
    cas, _, _ = setup(folder, basis, k, name)
    # Set up the symmetry links and an energy reference. No reference vector
    # or eigenvalue enters the initial state or objective.
    reference = cas.kernel()[0]
    sol = cas.fcisolver
    assert sol.converged
    cas.ci = None
    h, core = cas.get_h1eff()
    eri = cas.get_h2eff()
    ne = cas.nelecas
    op = fci.direct_spin1.absorb_h1e(h, eri, k, ne, 0.5)
    addr = np.hstack(sol.sym_allowed_idx)
    diag = fci.direct_spin1.make_hdiag(h, eri, k, ne).ravel()[addr]
    links = tuple(fci.cistring.gen_linkstr_index_trilidx(range(k), i) for i in ne)
    d = len(diag)
    n = 1 << (d - 1).bit_length()
    order = np.argsort(diag, kind="stable")
    base = diag[order[0]]
    scale = 2.0 ** (0.5 * np.floor(np.log2(np.arange(1, n))))
    tree = Tree(folder / "worker")

    def action(x):
        v = np.empty(d)
        v[order] = x[:d]
        hx = x.copy()
        hv = np.asarray(sol.contract_2e(op, v, k, ne, links)).ravel()
        hx[:d] = hv[order] - base * x[:d]
        return hx

    def fun(z):
        a = np.pi / 2 + scale * z
        x = tree.mix(tree.state(a))
        hx = action(x)
        norm = x @ x
        e = x @ hx / norm
        return e, scale * tree.grad(a, tree.mix(2 * (hx - e * x) / norm))

    result = minimize(
        fun,
        np.zeros(n - 1),
        jac=True,
        method="L-BFGS-B",
        options=dict(maxiter=1400, ftol=1e-12, gtol=1e-7),
    )
    x = tree.mix(tree.state(np.pi / 2 + scale * result.x))
    pad = np.linalg.norm(x[d:])
    x[d:] = 0
    x /= np.linalg.norm(x)
    hx = action(x)
    residual = np.linalg.norm(hx - (x @ hx) * x)
    v = np.zeros(d)
    v[order] = x[:d]
    spin = v @ np.asarray(sol.contract_ss(v, k, ne)).ravel()
    e = (
        core
        + v @ np.asarray(sol.undo_fix_spin().contract_2e(op, v, k, ne, links)).ravel()
    )
    print(
        basis,
        k,
        name,
        d,
        e,
        reference,
        e - reference,
        spin,
        residual,
        pad,
        result.nit,
        int(result.success),
        time.perf_counter() - start,
        sep=",",
    )


if __name__ == "__main__":
    lib.num_threads(1)
    run(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4])
