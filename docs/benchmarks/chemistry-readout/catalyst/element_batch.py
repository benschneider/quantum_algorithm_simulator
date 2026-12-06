"""Matched single and batched contractions through the weighted Rust plan."""

import ctypes as ct
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter as clock
import numpy as np
import element_series as e

CASES = {
    "Be": ("Be", False),
    "H2O": ("H2O", True),
    "Mn": ("23", False),
    "MnMixed": ("23", True),
    "Dense": ("23", True),
}
TILES = (1, 2, 4, 8, 16, 32)


def evaluator(a, ps, tile):
    p = len(a.mix)
    f = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    call = a.dll.weighted_many
    call.argtypes = [ct.c_void_p, ct.c_size_t, ct.c_size_t, ct.c_size_t, f, f]
    call.restype = ct.c_bool
    raw = np.empty((len(ps), p + 1))

    def evaluate():
        angles = np.ascontiguousarray(ps @ a.mix.T)
        if not call(a.handle, len(ps), p, tile, angles, raw):
            raise ValueError("failed")
        return np.column_stack([raw[:, 0], raw[:, 1:] @ a.mix])

    return evaluate


def worker(folder, case, tile):
    key, mixed = CASES[case]
    encoded, ps, _, _ = e.setup(key, 112, mixed)
    a = e.Auto(folder, "dense" if case == "Dense" else key, "auto", encoded=encoded)
    evaluate = evaluator(a, ps, tile)
    y = evaluate()
    t = clock()
    for _ in range(24):
        evaluate()
    us = (clock() - t) * 1e6 / (24 * len(ps))
    print(
        json.dumps(
            [
                dict(
                    case=case,
                    tile=tile,
                    us_per_frame=us,
                    rss_MiB=e.old.rss(),
                    coefficients=int(a.info[0]),
                ),
                y.tolist(),
            ]
        )
    )
    a.close()


def sparsity(folder):
    """Reconstruct the Mn coefficient table for the three local factors."""
    dims = e.MODELS["23"][0]
    assert dims == (5, 7, 8, 8)
    a, b, c, d = np.indices(dims).reshape(4, -1)
    s = e.old.signs(dims)
    h = np.load(folder / "23.npy")
    v = np.tril(h + h.T)
    np.fill_diagonal(v, h.diagonal())
    i, j = np.nonzero(v)

    def pair(x):
        u = np.maximum(x[i], x[j])
        return u * (u + 1) // 2 + np.minimum(x[i], x[j])

    table = np.zeros((820, 28, 36))
    np.add.at(table, (pair(a + 5 * c), pair(b), pair(d)), s[i] * s[j] * v[i, j])
    nz = table.reshape(820, -1) != 0
    print(
        f"{nz.sum()} nonzeros in {nz.size} entries, {nz.any(1).sum()} active rows, {nz.any(0).sum()} active columns"
    )


def bench(folder, work):
    for name in ["worker", "23.npy", "23-core.npy", "23-audit.npz"]:
        (work / name).symlink_to((folder / name).resolve())
    refs = {}
    for case, (key, mixed) in CASES.items():
        if case == "Dense":
            size = np.prod(e.MODELS["23"][0])
            a = np.random.default_rng(814).standard_normal((size, size))
            a = (a + a.T) / np.sqrt(2 * size)
            assert np.all(a != 0)
            np.save(work / "dense.npy", a)
            np.save(work / "dense-core.npy", 0.0)
            op = a.__matmul__
        else:
            op = e.operator(work, key)
        refs[case] = e.reference(key, 112, op, mixed)[0]
    times = []
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    for rep in range(5):
        for case in CASES:
            tiles = TILES if case == "Mn" else (1, 32)
            order = np.random.default_rng(831 + rep).permutation(tiles)
            for tile in order:
                r, y = json.loads(
                    subprocess.check_output(
                        [sys.executable, __file__, str(work), case, str(tile)], env=env
                    )
                )
                ref = refs[case]
                assert ref.shape == np.shape(y)
                err = abs(ref - y)
                assert err.max() < 1e-10
                times.append(
                    dict(
                        **r,
                        rep=rep,
                        energies=len(err),
                        gradients=err[:, 1:].size,
                        energy_error=err[:, 0].max(),
                        gradient_error=err[:, 1:].max(),
                    )
                )
    summary = []
    for case in CASES:
        for tile in TILES:
            rows = [r for r in times if r["case"] == case and r["tile"] == tile]
            if not rows:
                continue
            r = dict(rows[0])
            del r["rep"]
            for k in ["us_per_frame", "rss_MiB"]:
                r[k] = np.median([row[k] for row in rows])
            for k in ["energy_error", "gradient_error"]:
                r[k] = max(row[k] for row in rows)
            summary.append(r)
    e.old.save(e.old.HERE / "element_batch_times.csv", times)
    e.old.save(e.old.HERE / "element_batch.csv", summary)


if __name__ == "__main__":
    path = Path(sys.argv[1])
    if sys.argv[2:] == ["--sparsity"]:
        sparsity(path)
    elif len(sys.argv) == 2:
        with tempfile.TemporaryDirectory() as tmp:
            bench(path, Path(tmp))
    else:
        worker(path, sys.argv[2], int(sys.argv[3]))
