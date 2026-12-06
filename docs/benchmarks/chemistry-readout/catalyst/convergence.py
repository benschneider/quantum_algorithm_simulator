"""Diagnose empty branches and stationary excited states in real tree searches."""

import csv
import sys
import tempfile
from math import comb
from pathlib import Path

import numpy as np
from pyscf import fci
from scipy.optimize import minimize
from variational import HERE, Tree, build, generate
from angle_workspace import AngleWorkspace


def angles(x):
    if len(x) == 1:
        return np.empty(0)
    work = AngleWorkspace(len(x))
    work.frame(x)
    return work.angles


def align(a, r):
    """Rebind only below edges whose sine or cosine is exactly zero."""
    out = a.copy()

    def visit(i, vec):
        if len(vec) < 4:
            return
        left, h = np.split(vec, 2)
        for j, w, f in [
            (2 * i + 1, left, np.cos(a[i] * 0.5)),
            (2 * i + 2, h, np.sin(a[i] * 0.5)),
        ]:
            if f != 0:
                visit(j, w)
            elif np.any(w):
                local = angles(w / np.max(np.abs(w)))
                k = 1
                while k < len(w):
                    out[j : j + k] = local[k - 1 : 2 * k - 1]
                    k *= 2
                    j = 2 * j + 1

    visit(0, r)
    return out


def initial(tree, m):
    a = np.zeros(len(m) - 1)
    x = tree.state(a)
    r = m[:, 0].copy()
    r[0] = 0.0
    b = align(a, r)
    assert np.array_equal(tree.state(b), x)
    norm = np.linalg.norm(r)
    assert norm > 0

    def ratio(a):
        return np.linalg.norm(tree.grad(a, 2 * r)) / norm

    assert abs(ratio(b) - 1) < 1e-12
    return b, ratio(a), ratio(b)


def optimize(tree, m, a):
    def obj(z):
        x = tree.state(z)
        hx = m @ x
        e = x @ hx / (x @ x)
        return e, tree.grad(z, 2 * (hx - e * x) / (x @ x))

    result = minimize(
        obj,
        a,
        jac=True,
        method="L-BFGS-B",
        options=dict(maxiter=200, ftol=1e-15, gtol=1e-10, maxls=30),
    )
    x = tree.state(result.x)
    return result.fun, result.nfev, np.linalg.norm(m @ x - result.fun * x)


def matrix(n, h, eri):
    d = comb(n, n // 2) ** 2
    order, m = fci.direct_spin1.pspace(h, eri, n, (n // 2, n // 2), np=d)
    assert np.array_equal(order, np.arange(d))
    out = np.eye(1 << (d - 1).bit_length())
    out[:d, :d] = m - m[0, 0] * np.eye(d)
    return out


def run(tree, source):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "ethylene_A",
            "water_A",
            "orbitals",
            "visible_before",
            "visible_after",
            "calls",
            "error_Eh",
            "residual_Eh",
        ]
    )
    for e, w, n, h, eri, _ in source:
        m = matrix(n, h, eri)
        a, before, after = initial(tree, m)
        energy, calls, residual = optimize(tree, m, a)
        out.writerow(
            [e, w, n, before, after, calls, energy - np.linalg.eigvalsh(m)[0], residual]
        )


def bridge(tmp):
    return Tree(
        build(Path(tmp), HERE / "pullback.rs", rustc_args=("--crate-type=cdylib",))
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(bridge(tmp), generate())
