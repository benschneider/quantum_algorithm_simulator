"""Check complex sector rotations through a separately built local bridge."""

import csv
import ctypes
import sys
from itertools import product
from types import SimpleNamespace

import numpy as np
from qulacs import QuantumState
from qulacs.gate import PauliRotation
from sector_bridge import N, restrict, lift


def check(tree, width, rank, seed):
    rng = np.random.default_rng(seed)
    steps = 64
    origin = int(rng.integers(1, 1 << width))
    basis = np.array(
        [
            (1 << i) | (int(rng.integers(1 << (width - rank))) << rank)
            for i in range(rank)
        ],
        dtype=np.uint64,
    )
    options = lift(basis)
    x = options[rng.integers(1 << rank, size=steps)]
    x[:rank] = basis
    z = rng.integers(1, 1 << width, size=steps, dtype=np.uint64)
    angle = rng.uniform(-4, 4, size=steps)
    u, v, sign, rows = restrict(tree, width, origin, x, z)
    assert len(rows) == rank
    addr = lift(rows, origin)
    state = np.zeros(1 << rank, dtype=complex)
    state[0] = 1
    ref = QuantumState(width)
    ref.set_computational_basis(origin)
    f = tree.lib.rotate
    f.argtypes = (
        N,
        np.ctypeslib.ndpointer(dtype=np.complex128, flags="C_CONTIGUOUS,ALIGNED"),
        ctypes.c_uint64,
        ctypes.c_uint64,
        ctypes.c_bool,
        ctypes.c_double,
    )
    f.restype = ctypes.c_bool
    worst = 0.0
    for i in range(steps):
        code = [
            (0, 1, 3, 2)[((int(x[i]) >> j) & 1) + 2 * ((int(z[i]) >> j) & 1)]
            for j in range(width)
        ]
        sites = [j for j, p in enumerate(code) if p]
        PauliRotation(sites, [code[j] for j in sites], -angle[i]).update_quantum_state(
            ref
        )
        if not f(len(state), state, int(u[i]), int(v[i]), bool(sign[i] < 0), angle[i]):
            raise ValueError("failed rotation")
        full = np.zeros(1 << width, dtype=complex)
        full[addr] = state
        exact = ref.get_vector()
        assert np.isfinite(full).all() and np.isfinite(exact).all()
        assert abs(np.linalg.norm(exact) - 1) < 1e-12
        worst = max(worst, np.linalg.norm(full - exact))
    assert worst < 1e-12
    uniforms = rng.random(4096)

    def shots(y):
        cdf = np.cumsum(abs(y) ** 2)
        return np.searchsorted(cdf, uniforms * cdf[-1])

    assert np.array_equal(shots(full), shots(exact))
    return width, rank, seed, steps, worst


def main(lib):
    tree = SimpleNamespace(lib=ctypes.CDLL(lib))
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["width", "rank", "seed", "rotations", "max_state_error"])
    for (width, rank), seed in product(
        ((8, 0), (8, 1), (8, 8), (12, 5), (16, 7)), range(311, 316)
    ):
        out.writerow(check(tree, width, rank, seed))


if __name__ == "__main__":
    main(sys.argv[1])
