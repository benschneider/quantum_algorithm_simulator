"""Small-mask bridge to the native planner for local benchmarks."""

import ctypes
import numpy as np

U = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS,ALIGNED")
D = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS,ALIGNED")
N = ctypes.c_size_t


def restrict(tree, width, origin, x, z):
    x, z = (np.ascontiguousarray(a, dtype=np.uint64) for a in (x, z))
    if x.shape != z.shape:
        raise ValueError("mask count mismatch")
    u, v = np.empty_like(x), np.empty_like(x)
    signs = np.empty(len(x))
    basis = np.empty(width, dtype=np.uint64)
    f = tree.lib.sector
    f.argtypes = (N, ctypes.c_uint64, N, U, U, U, U, D, U)
    f.restype = ctypes.c_ssize_t
    rank = f(width, origin, len(x), x, z, u, v, signs, basis)
    if rank < 0:
        raise ValueError("invalid sector")
    return u, v, signs, basis[:rank]


def lift(basis, origin=0):
    out = np.empty(1 << len(basis), dtype=np.uint64)
    out[0] = origin
    for i, b in enumerate(basis):
        n = 1 << i
        out[n : 2 * n] = out[:n] ^ b
    return out
