"""Search signed states using Quantsim gradients from a common reference determinant."""

import csv
import ctypes
import sys
import tempfile
from pathlib import Path

import numpy as np
from pyscf import fci
from scipy.linalg import hadamard
from scipy.optimize import minimize
from water_cycle import HERE, build, generate


class Tree:
    def __init__(self, path):
        self.lib = ctypes.CDLL(str(path))
        array = np.ctypeslib.ndpointer(
            dtype=np.float64, ndim=1, flags="C_CONTIGUOUS,ALIGNED"
        )
        for op, k in [(self.lib.state, 2), (self.lib.gradient, 3), (self.lib.mix, 1)]:
            op.argtypes = (ctypes.c_size_t,) + (array,) * k
            op.restype = ctypes.c_bool

        self.lib.haar.argtypes = (ctypes.c_size_t, array, array, ctypes.c_bool)
        self.lib.haar.restype = ctypes.c_bool

    def haar(self, x, inverse=False):
        y = np.empty_like(x)
        if not self.lib.haar(len(x), x, y, inverse):
            raise ValueError("invalid size")
        return y

    def mix(self, x):
        y = x.copy()
        if not self.lib.mix(len(y), y):
            raise ValueError("invalid size")
        return y

    def state(self, a):
        x = np.empty(len(a) + 1)
        if not self.lib.state(len(x), a, x):
            raise ValueError("invalid angles")
        return x

    def grad(self, a, w):
        if len(w) != len(a) + 1:
            raise ValueError("invalid weights")
        g = np.empty(len(a))
        if not self.lib.gradient(len(w), a, w, g):
            raise ValueError("invalid frame")
        return g


MODES = ("plain", "mixed", "balanced", "reflection")


def optimize(tree, h, mode, verify):
    d = len(h)
    n = 1 << (d - 1).bit_length()
    # Set the determinant reference energy to zero and pad with uncoupled states at +1 Eh.
    m = np.eye(n)
    m[:d, :d] = h - h[0, 0] * np.eye(d)
    mix = mode != "plain"
    if mode == "reflection":
        v = np.full(n, -1 / np.sqrt(n))
        v[0] += 1
        v /= np.linalg.norm(v)

        def transform(x):
            return x - 2 * (v @ x) * v
    elif mode == "haar":
        transform = tree.haar
    elif mix:
        transform = tree.mix
        if verify:
            check = np.random.default_rng(11).normal(size=n)
            assert (
                np.linalg.norm(transform(check) - hadamard(n) @ check / np.sqrt(n))
                < 1e-11
            )
    else:

        def transform(x):
            return x

    def apply(x):
        y = m @ transform(x)
        return tree.haar(y, True) if mode == "haar" else transform(y)

    a0 = np.full(n - 1, np.pi / 2 if mix else 0.0)
    scale = np.ones(n - 1)
    if mode in ("balanced", "reflection", "haar"):
        scale = 2.0 ** (0.5 * np.floor(np.log2(np.arange(1, n))))

    def obj(z):
        a = a0 + scale * z
        x = tree.state(a)
        hx = apply(x)
        norm = x @ x
        energy = (x @ hx) / norm
        return energy, scale * tree.grad(a, 2 * (hx - energy * x) / norm)

    z = np.zeros(n - 1)
    assert np.linalg.norm(transform(tree.state(a0)) - np.eye(1, n)[0]) < 1e-12
    assert abs(obj(z)[0]) < 1e-12
    err = None
    if verify:
        probe = np.random.default_rng(311).normal(size=n - 1) * 0.15 / scale
        a = a0 + scale * probe
        x = tree.state(a)
        w = 2 * (apply(x) - obj(probe)[0] * x) / (x @ x)
        g = obj(probe)[1]
        err = 0.0
        for i in range(n - 1):
            delta = np.zeros(n - 1)
            delta[i] = np.pi
            expected = (
                scale[i] * (w @ (tree.state(a + delta) - tree.state(a - delta))) * 0.25
            )
            err = max(err, abs(expected - g[i]))
        assert err < 1e-11
    result = minimize(
        obj,
        z,
        jac=True,
        method="L-BFGS-B",
        options=dict(maxiter=200, ftol=1e-15, gtol=1e-10, maxls=30),
    )
    x = tree.state(a0 + scale * result.x)
    x = transform(x)
    residual = np.linalg.norm((h - h[0, 0] * np.eye(d)) @ x[:d] - result.fun * x[:d])
    return dict(
        energy=result.fun,
        nit=result.nit,
        nfev=result.nfev,
        success=int(result.success),
        residual=residual,
        padding=np.linalg.norm(x[d:]),
        grad_check=err,
    )


def run(tree, source):
    out = None
    for e, w, n, h, eri, core in source:
        from math import comb

        d = comb(n, n // 2) ** 2
        order, m = fci.direct_spin1.pspace(h, eri, n, (n // 2, n // 2), np=d)
        assert np.array_equal(order, np.arange(d))
        records = {mode: optimize(tree, m, mode, e == 2 and w == 2.8) for mode in MODES}
        exact = np.linalg.eigvalsh(m - m[0, 0] * np.eye(d))[0]
        for mode, record in records.items():
            row = dict(
                ethylene_A=e,
                water_A=w,
                orbitals=n,
                mode=mode,
                reference_Eh=core + m[0, 0] + exact,
                error_Eh=record["energy"] - exact,
                **record,
            )
            if out is None:
                out = csv.DictWriter(
                    sys.stdout, fieldnames=list(row), lineterminator="\n"
                )
                out.writeheader()
            out.writerow(row)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        worker = build(
            Path(tmp), HERE / "pullback.rs", rustc_args=("--crate-type=cdylib",)
        )
        run(Tree(worker), generate())
