"""Matched energy and full gradient on two MnO2(-) anion sectors."""

import ctypes as ct
from functools import reduce
from pathlib import Path
from time import perf_counter as clock
import csv
import json
import os
import resource
import subprocess
import sys
import numpy as np
from scipy.linalg import hadamard, qr
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
DIMS = {6: (3, 3), 23: (5, 7, 8, 8)}


def lib(folder):
    lbr = ct.CDLL(str(folder / "worker"))
    ptr = ct.c_void_p
    a = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    u = np.ctypeslib.ndpointer(dtype=np.uint32, flags="C_CONTIGUOUS")
    lbr.plans_new.argtypes = [ct.c_size_t, ct.c_size_t, u]
    lbr.plans_new.restype = ptr
    lbr.plans_free.argtypes = [ptr]
    lbr.plans_free.restype = None
    for fn, types in [
        (lbr.plans_eval, [ptr, a, a]),
        (lbr.state, [ct.c_size_t, a, a]),
        (lbr.gradient, [ct.c_size_t, a, a, a]),
    ]:
        fn.argtypes = types
        fn.restype = ct.c_bool
    return lbr


def size(d):
    return 1 << (d - 1).bit_length()


def control(d):
    n = size(d)
    nodes = []
    mix = np.zeros((n - 1, n - 1))
    for layer in range(n.bit_length() - 1):
        width = 1 << layer
        sl = slice(width - 1, 2 * width - 1)
        mix[sl, sl] = hadamard(width) / width
        nodes.extend(
            width - 1 + j for j in range(width) if (2 * j + 1) * n // (2 * width) < d
        )
    assert len(nodes) == d - 1
    return np.array(nodes), mix[:, nodes].copy()


def basis(d):
    pauli = [
        np.eye(2),
        np.array([[0, 1], [1, 0]]),
        np.array([[0, -1j], [1j, 0]]),
        np.diag([1, -1]),
    ]
    q = size(d).bit_length() - 1
    words = []
    mats = []
    for w in range(4**q):
        digits = [(w >> (2 * i)) & 3 for i in reversed(range(q))]
        if digits.count(2) % 2:
            continue
        words.append(w)
        mats.append(reduce(np.kron, [pauli[i] for i in digits]).real[:d, :d].ravel())
    mats = np.array(mats)
    rank = d * (d + 1) // 2
    indices = qr(mats.T, pivoting=True, mode="economic")[2][:rank]
    kept = mats[indices]
    dual = np.linalg.solve(kept @ kept.T, kept)
    assert np.max(abs(dual @ kept.T - np.eye(rank))) < 1e-12
    return np.array(words, dtype="u4")[indices], dual


def signs(dims):
    i = np.indices(dims)
    return (1 - 2 * (np.sum(i[:-1] * i[1:], axis=0) % 2)).ravel()


def frames(k):
    n = sum(d - 1 for d in DIMS[k])
    rng = np.random.default_rng(715 + k)
    return np.vstack(
        [
            np.zeros(n),
            np.full(n, np.pi),
            np.full(n, np.pi / 2),
            np.full(n, -np.pi / 2),
            rng.uniform(-np.pi, np.pi, (28, n)),
        ]
    )


def tensor(xs):
    return reduce(lambda a, b: np.multiply.outer(a, b).ravel(), xs)


def adjoint(vecs, weights):
    if len(vecs) == 1:
        return [weights]
    x, y = vecs
    w = weights.reshape(len(x), len(y))
    return [w @ y, x @ w]


class Plan:
    def __init__(self, folder, k, mode):
        self.handles = {}
        self.dll = lib(folder)
        dims = self.dims = DIMS[k]
        self.mode = mode
        m = np.load(folder / f"{k}.npy")
        self.core = float(np.load(folder / f"{k}-core.npy"))
        self.controls = {d: control(d) for d in set(dims)}
        self.slices = []
        off = 0
        for d in dims:
            self.slices.append(slice(off, off + d - 1))
            off += d - 1
        # Fold the fixed CZ signs into the operator for both methods.
        sign = signs(dims)
        m *= sign[:, None]
        m *= sign[None, :]
        if mode in ("direct", "dense"):
            self.h = csr_matrix(m) if mode == "direct" else m
            return
        axes = [i for j in range(len(dims)) for i in (j, j + len(dims))]
        coeff = m.reshape(dims + dims).transpose(axes).reshape([d * d for d in dims])
        self.count = {}
        self.pairs = {}
        bases = {}
        for d in dims:
            if d not in bases and mode == "factored":
                i, j = np.triu_indices(d)
                dual = np.zeros((len(i), d, d))
                row = np.arange(len(i))
                dual[row, i, j] = dual[row, j, i] = 1.0
                bases[d] = dual.reshape(len(i), -1)
                self.pairs[d] = (i, j)
            if d not in bases:
                words, dual = basis(d)
                bases[d] = dual
                self.count[d] = len(words)
                self.handles[d] = self.dll.plans_new(d, len(words), words)
                if not self.handles[d]:
                    raise ValueError("Pauli plan rejected")
            coeff = np.tensordot(coeff, bases[d].T, axes=(0, 0))
        self.h = np.ascontiguousarray(
            coeff.reshape(int(np.prod(coeff.shape[: len(dims) // 2])), -1)
        )

    def close(self):
        for handle in self.handles.values():
            if handle:
                self.dll.plans_free(handle)
        self.handles.clear()

    def direct(self, param):
        vecs = []
        angles = []
        for d, sl in zip(self.dims, self.slices):
            a = np.zeros(size(d) - 1)
            a[self.controls[d][0]] = param[sl]
            x = np.empty(size(d))
            if not self.dll.state(len(x), a, x):
                raise ValueError("state")
            vecs.append(x[:d])
            angles.append(a)
        half = len(vecs) // 2
        if self.mode == "factored":
            features = []
            for d, v in zip(self.dims, vecs):
                i, j = self.pairs[d]
                features.append(v[i] * v[j])
            left, right = tensor(features[:half]), tensor(features[half:])
            wl, wr = self.h @ right, left @ self.h
            energy = left @ wl
            fw = adjoint(features[:half], wl) + adjoint(features[half:], wr)
            weights = []
            for d, v, f in zip(self.dims, vecs, fw):
                i, j = self.pairs[d]
                weights.append(
                    np.bincount(i, f * v[j], minlength=d)
                    + np.bincount(j, f * v[i], minlength=d)
                )
        else:
            left, right = tensor(vecs[:half]), tensor(vecs[half:])
            x = tensor([left, right])
            hx = self.h @ x
            energy = x @ hx
            wl, wr = adjoint([left, right], 2 * hx)
            weights = adjoint(vecs[:half], wl) + adjoint(vecs[half:], wr)
        g = np.empty_like(param)
        for d, a, weight, sl in zip(self.dims, angles, weights, self.slices):
            w = np.zeros(size(d))
            w[:d] = weight
            grad = np.empty(len(a))
            if not self.dll.gradient(len(w), a, w, grad):
                raise ValueError("gradient")
            g[sl] = grad[self.controls[d][0]]
        return energy, g

    def pauli(self, param):
        vecs = []
        jacs = []
        for d, sl in zip(self.dims, self.slices):
            _, mix = self.controls[d]
            y = np.empty((self.count[d], size(d)))
            if not self.dll.plans_eval(self.handles[d], mix @ param[sl], y):
                raise ValueError("response")
            vecs.append(y[:, 0])
            jacs.append(y[:, 1:] @ mix)
        half = len(vecs) // 2
        left, right = tensor(vecs[:half]), tensor(vecs[half:])
        wl = self.h @ right
        wr = left @ self.h
        weights = adjoint(vecs[:half], wl) + adjoint(vecs[half:], wr)
        return left @ wl, np.concatenate([w @ j for w, j in zip(weights, jacs)])


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        2**20 if sys.platform == "darwin" else 1024
    )


def worker(folder, k, mode, factory=Plan):
    x = frames(k)
    base = rss()
    start = clock()
    plan = factory(folder, k, mode)
    setup_ms = 1000 * (clock() - start)
    post = rss()
    evaluate = plan.pauli if mode == "pauli" else plan.direct
    start = clock()
    evaluate(x[0])
    first_us = 1e6 * (clock() - start)
    values = []
    for t in x:
        e, g = evaluate(t)
        values.append([e, *g])
    start = clock()
    for _ in range(6):
        for t in x:
            evaluate(t)
    warm = 1e6 * (clock() - start) / (6 * len(x))
    peak = rss()
    plan.close()
    print(
        json.dumps(
            [
                dict(
                    k=k,
                    mode=mode,
                    base_MiB=base,
                    setup_ms=setup_ms,
                    setup_peak_MiB=post,
                    first_us=first_us,
                    warm_us=warm,
                    peak_MiB=peak,
                ),
                values,
            ]
        )
    )


if __name__ == "__main__" and len(sys.argv) == 4:
    worker(Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3])


def save(path, rows):
    with path.open("w") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def bench(folder):
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )
    outputs = {}
    stats = []
    for rep in range(8):
        for k in (6, 23):
            modes = ["dense", "direct", "pauli", "factored"]
            if rep >= 4:
                modes.reverse()
            for mode in modes[rep % 4 :] + modes[: rep % 4]:
                raw = subprocess.check_output(
                    [sys.executable, __file__, str(folder), str(k), mode], env=env
                )
                r, vs = json.loads(raw)
                stats.append(dict(rep=rep, **r))
                x = np.array(vs)
                assert x.shape == (32, 1 + frames(k).shape[1])
                assert np.array_equal(x, outputs.setdefault((k, mode), x))
    save(HERE / "manganese_plan_times.csv", stats)
    np.savez(
        folder / "outputs.npz", **{f"{k}-{mode}": x for (k, mode), x in outputs.items()}
    )


if __name__ == "__main__" and len(sys.argv) == 2:
    bench(Path(sys.argv[1]))
