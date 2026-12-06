"""Matrix-free ground-state search on periodic transverse Ising rings."""

import csv
import ctypes
import json
import random
import resource
import subprocess
import sys
import tempfile
import time
from itertools import product

import numpy as np
from convergence import bridge, angles
from variational import Tree
from streaming import METHODS

CHOICES = ("stored", "single", "local", "low16", "ends16")


def couplings(width, kind):
    if kind == "uniform":
        return np.ones((2, width))
    return np.random.default_rng(311).uniform(0.6, 1.4, size=(2, width))


def exact(j, h):
    b = np.diag(h)
    for i in range(len(j) - 1):
        b[i + 1, i] = -j[i]
    b[0, -1] = j[-1]
    return -np.linalg.svd(b, compute_uv=False).sum()


def operator(tree, j, h):
    width = len(j)
    n = 1 << width
    ids = np.arange(n)
    diag = np.zeros(n)
    for i, field in enumerate(h):
        diag += field * (2 * ((ids >> i) & 1) - 1)
    masks = np.array(
        [(1 << i) ^ (1 << ((i + 1) % width)) for i in range(width)], dtype=np.uintp
    )
    c = -j.copy()
    array = np.ctypeslib.ndpointer(
        dtype=np.float64, ndim=1, flags="C_CONTIGUOUS,ALIGNED"
    )
    idx = np.ctypeslib.ndpointer(dtype=np.uintp, ndim=1, flags="C_CONTIGUOUS,ALIGNED")
    f = tree.lib.xor_sum
    f.argtypes = (ctypes.c_size_t, array, array, ctypes.c_size_t, idx, array, array)
    f.restype = ctypes.c_bool

    def apply(x):
        y = np.empty(n)
        if x.shape != (n,) or not f(n, x, diag, width, masks, c, y):
            raise ValueError("bad vector")
        return y

    return apply


def check(tree):
    # Independent tensor-product construction, including wraparound and bit order.
    X = np.array([[0.0, 1.0], [1.0, 0.0]])
    Z = np.diag([1.0, -1.0])
    for width, kind in product((4, 6, 8), ("uniform", "random")):

        def term(sites, pauli):
            a = np.ones((1, 1))
            for i in reversed(range(width)):
                a = np.kron(a, pauli if i in sites else np.eye(2))
            return a

        j, h = couplings(width, kind)
        m = sum(
            -j[i] * term([i, (i + 1) % width], X) - h[i] * term([i], Z)
            for i in range(width)
        )
        apply = operator(tree, j, h)
        assert np.max(abs(np.array([apply(x) for x in np.eye(len(m))]) - m)) < 1e-12
        assert abs(np.linalg.eigvalsh(m)[0] - exact(j, h)) < 1e-12


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        2**20 if sys.platform == "darwin" else 1024
    )


def one(tree, width, kind, method, budget, matched=False):
    j, h = couplings(width, kind)
    op = operator(tree, j, h)
    n = 1 << width
    x = np.zeros(n)
    x[0] = 1.0
    calls = 0

    def apply(x):
        nonlocal calls
        calls += 1
        return op(x)

    before = rss()
    start = time.perf_counter()
    opts = dict(tolerance=1e-8) if matched else {}
    v = METHODS[method](apply, x, budget, **opts)
    elapsed = time.perf_counter() - start
    peak = rss()
    v /= np.linalg.norm(v)
    y = tree.state(angles(v))
    err = np.linalg.norm(v - y)
    hy = op(y)
    e = (y @ hy) / (y @ y)
    ref = exact(j, h)
    assert calls <= budget and e >= ref - 1e-10 and err < 1e-12
    if matched:
        assert np.linalg.norm(hy - e * y) <= 1e-8
    return dict(
        width=width,
        kind=kind,
        method=method,
        budget=budget,
        calls=calls,
        seconds=elapsed,
        before_MiB=before,
        search_MiB=peak,
        peak_MiB=rss(),
        reference=ref,
        error=e - ref,
        residual=np.linalg.norm(hy - e * y),
        state_error=err,
    )


def run(tmp, matched=False):
    tree = bridge(tmp)
    check(tree)
    out = None
    jobs = list(
        product(
            range(3),
            (18,),
            ("uniform", "random"),
            [m for m in CHOICES if not matched or m != "local"],
        )
    )
    random.Random(311).shuffle(jobs)
    for rep, width, kind, method in jobs:
        command = [sys.executable, __file__, tree.lib._name, str(width), kind, method]
        if matched:
            command.append("matched")
        row = dict(rep=rep, **json.loads(subprocess.check_output(command, text=True)))
        if out is None:
            out = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            out.writeheader()
        out.writerow(row)


if __name__ == "__main__":
    matched = sys.argv[-1] == "matched"
    if len(sys.argv) > 2:
        print(
            json.dumps(
                one(
                    Tree(sys.argv[1]),
                    int(sys.argv[2]),
                    sys.argv[3],
                    sys.argv[4],
                    128 if matched else 64,
                    matched,
                )
            )
        )
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(tmp, matched)
