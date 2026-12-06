"""Infer flip sectors with Quantsim and compare matched spin searches."""

import csv
import ctypes
import json
import random
import subprocess
import sys
import tempfile
import time
from itertools import product
from pathlib import Path

import numpy as np
from spin_search import Tree, bridge, angles, couplings, exact, rss, METHODS

from sector_bridge import U, D, N, restrict, lift

KINDS = ("uniform", "random", "split", "broken")
SOLVERS = ("single", "low16")
WIDTH = 18


def terms(kind):
    j, h = couplings(WIDTH, kind)
    size = 6 if kind == "split" else WIDTH
    neighbors = [i // size * size + (i + 1) % size for i in range(WIDTH)]
    bits = 1 << np.arange(WIDTH, dtype=np.uint64)
    x = np.r_[bits ^ bits[neighbors], np.zeros_like(bits)]
    z = np.r_[np.zeros_like(bits), bits]
    c = -np.r_[j, h]
    ref = sum(exact(j[k : k + size], h[k : k + size]) for k in range(0, WIDTH, size))
    if kind == "broken":
        x = np.r_[x, np.uint64(1)]
        z = np.r_[z, np.uint64(0)]
        c = np.r_[c, -0.4]
        ref = None
    return x, z, c, ref


def op(tree, rank, x, z, c):
    assert not np.any((x != 0) & (z != 0))
    f = tree.lib.xor_sum
    assert ctypes.sizeof(N) == 8
    f.argtypes = (N, D, D, N, U, D, D)
    f.restype = ctypes.c_bool
    n = 1 << rank
    ids = np.arange(n, dtype=np.uint64)
    diag = np.zeros(n)
    for mask, coef in zip(z[x == 0], c[x == 0], strict=True):
        diag += coef * (1.0 - 2.0 * (np.bitwise_count(ids & mask) % 2))
    masks = x[x != 0]
    weights = c[x != 0]

    def apply(a):
        if a.shape != (n,):
            raise ValueError("invalid input length")
        out = np.empty(n)
        if not f(n, a, diag, len(masks), masks, weights, out):
            raise ValueError("invalid operator")
        return out

    return apply


def one(tree, kind, mode, solver, save):
    x, z, c, ref = terms(kind)
    before = rss()
    start = time.perf_counter()
    if mode == "sector":
        u, v, sign, basis = restrict(tree, WIDTH, 0, x, z)
        weights = sign * c
    else:
        u, v, weights = x, z, c
        basis = 1 << np.arange(WIDTH, dtype=np.uint64)
    planned = time.perf_counter()
    rank = len(basis)
    operator = op(tree, rank, u, v, weights)
    a = np.zeros(1 << rank)
    a[0] = 1.0
    calls = 0

    def apply(a):
        nonlocal calls
        calls += 1
        return operator(a)

    built = time.perf_counter()
    y = METHODS[solver](apply, a, 128, tolerance=1e-8)
    end = time.perf_counter()
    peak = rss()
    y /= np.linalg.norm(y)
    prepared = tree.state(angles(y))
    err = np.linalg.norm(y - prepared)
    assert err < 1e-12
    lifted = np.zeros(1 << WIDTH)
    lifted[lift(basis)] = prepared
    if lifted[0] < 0:
        lifted *= -1
    h = op(tree, WIDTH, x, z, c)(lifted)
    e = (lifted @ h) / (lifted @ lifted)
    residual = np.linalg.norm(h - e * lifted)
    assert residual <= 1e-8 and (ref is None or abs(e - ref) < 1e-10)
    if save != "-":
        np.save(save, lifted)
    return dict(
        kind=kind,
        mode=mode,
        solver=solver,
        rank=rank,
        calls=calls,
        plan_us=(planned - start) * 1e6,
        setup_s=built - planned,
        search_s=end - built,
        total_s=end - start,
        before_MiB=before,
        search_MiB=peak,
        verified_MiB=rss(),
        energy=e,
        reference=ref,
        residual=residual,
        state_error=err,
    )


def run(tmp):
    tree = bridge(tmp)
    out = None
    jobs = list(product(range(3), KINDS, ("full", "sector"), SOLVERS))
    random.Random(311).shuffle(jobs)
    for rep, kind, mode, solver in jobs:
        save = Path(tmp) / f"{kind}-{solver}-{mode}.npy" if rep == 0 else "-"
        record = subprocess.check_output(
            [sys.executable, __file__, tree.lib._name, kind, mode, solver, str(save)],
            text=True,
        )
        row = dict(rep=rep, **json.loads(record))
        if out is None:
            out = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            out.writeheader()
        out.writerow(row)
    for kind, solver in product(KINDS, SOLVERS):
        a, b = [
            np.load(Path(tmp) / f"{kind}-{solver}-{mode}.npy")
            for mode in ("full", "sector")
        ]
        err = np.linalg.norm(a - b)
        assert err < 1e-7
        uniforms = np.random.default_rng(311).random(4096)

        def shots(x):
            cdf = np.cumsum(x**2)
            return np.searchsorted(cdf, uniforms * cdf[-1])

        assert np.array_equal(shots(a), shots(b))
        print("verified", kind, solver, err, file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(one(Tree(sys.argv[1]), *sys.argv[2:])))
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(tmp)
