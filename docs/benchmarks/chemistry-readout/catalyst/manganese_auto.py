"""Compare generic weighted response with manual plans on unchanged molecular trials."""

import ctypes as ct
import json
from pathlib import Path
import os
import sys
import subprocess
import numpy as np
import manganese_plan as old
from scipy.linalg import block_diag


def encode(dims):
    # Only the problem definition knows the mixed-radix layout.
    gates = []
    lows = []
    offset = slot = 0
    addr = np.zeros(dims, dtype=np.uint64)
    for d, coord in zip(dims, np.indices(dims)):
        lows.append(offset)
        addr |= coord.astype(np.uint64) << offset
        bits = (d - 1).bit_length()
        for layer in range(bits):
            target = 1 << (offset + bits - layer - 1)
            for mask in range(1 << layer):
                gates.append((target, target | (mask * target * 2), slot))
                slot += 1
        offset += bits
    gates.extend((a, b, 2**64 - 1) for a, b in zip(lows, lows[1:]))
    mix = block_diag(*[old.control(d)[1] for d in dims])
    return offset, np.array(gates, dtype="u8"), addr.ravel(), mix


def decompose(n, addr, m):
    size = 1 << n
    assert size <= 16
    indices = np.arange(size)
    h = np.zeros((size, size))
    h[np.ix_(addr, addr)] = m
    obs = []
    coef = []
    mats = []
    for x in range(size):
        for z in range(size):
            ys = (x & z).bit_count()
            if ys % 2:
                continue
            p = np.zeros_like(h)
            p[indices ^ x, indices] = [
                (-1) ** ((j & z).bit_count() + ys // 2) for j in range(size)
            ]
            c = np.vdot(h, p) / size
            if abs(c) > 1e-12:
                obs.append((x, z))
                coef.append(c)
                mats.append(p)
    assert np.linalg.norm(np.einsum("t,tij->ij", coef, mats) - h) < 1e-10
    return np.array(obs, dtype="u8"), np.array(coef), np.array(mats)


class Auto:
    def __init__(self, folder, k, mode, *, dims=None, encoded=None, cap=None):
        self.dll = old.lib(folder)
        self.mode = mode
        ptr = ct.c_void_p
        cnt = ct.c_size_t
        u = np.ctypeslib.ndpointer(dtype=np.uint64, flags="C_CONTIGUOUS")
        f = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        self.dll.weighted_new.argtypes = [cnt, cnt, cnt, u, cnt, u, f, u]
        self.dll.weighted_new.restype = ptr
        self.dll.global_new.argtypes = [cnt, cnt, cnt, u, cnt, u]
        self.dll.global_new.restype = ptr
        self.dll.weighted_eval.argtypes = [ptr, cnt, f, f]
        self.dll.weighted_eval.restype = ct.c_bool
        self.dll.weighted_free.argtypes = [ptr]
        self.dll.weighted_free.restype = None
        m = np.load(folder / f"{k}.npy")
        self.core = float(np.load(folder / f"{k}-core.npy"))
        n, gates, addr, self.mix = (
            encode(old.DIMS[k] if dims is None else dims)
            if encoded is None
            else encoded
        )
        self.addr = addr
        p = len(self.mix)
        if mode == "global":
            self.obs, self.coef, self.mats = decompose(n, addr, m)
            self.handle = self.dll.global_new(
                n, p, len(gates), gates, len(self.obs), self.obs
            )
        else:
            self.info = np.zeros(n + 2, dtype="u8")
            args = n, p, len(gates), gates, len(addr), addr, m, self.info
            if cap is None:
                self.handle = self.dll.weighted_new(*args)
            else:
                fn = self.dll.weighted_new_cap
                fn.argtypes = [*self.dll.weighted_new.argtypes, cnt]
                fn.restype = ptr
                self.handle = fn(*args, cap)
        if not self.handle:
            raise ValueError("plan declined")

    def terms(self, params):
        raw = np.empty((len(self.obs), len(self.mix) + 1))
        if not self.dll.plans_eval(self.handle, self.mix @ params, raw):
            raise ValueError("global")
        return raw

    def direct(self, params):
        if self.mode == "global":
            out = self.coef @ self.terms(params)
        else:
            out = np.empty(len(self.mix) + 1)
            if not self.dll.weighted_eval(
                self.handle, len(self.mix), self.mix @ params, out
            ):
                raise ValueError("weighted")
        return out[0], out[1:] @ self.mix

    def close(self):
        if self.mode == "global":
            self.dll.plans_free(self.handle)
        else:
            self.dll.weighted_free(self.handle)


def bench(folder):
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )
    stats = []
    outputs = {}
    for k in (6, 23):
        modes = ["auto", "pauli", "direct", "dense", "factored"] + (
            ["global"] if k == 6 else []
        )
        for rep in range(2 * len(modes)):
            order = modes[rep % len(modes) :] + modes[: rep % len(modes)]
            if rep >= len(modes):
                order.reverse()
            for mode in order:
                raw = subprocess.check_output(
                    [sys.executable, __file__, str(folder), str(k), mode], env=env
                )
                r, vs = json.loads(raw)
                stats.append(dict(rep=rep, **r))
                key = f"{k}-{mode}"
                assert np.array_equal(vs, outputs.setdefault(key, vs))
    old.save(old.HERE / "manganese_auto_times.csv", stats)
    np.savez(folder / "auto_outputs.npz", **outputs)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if len(sys.argv) == 2:
        bench(folder)
    else:
        k, mode = int(sys.argv[2]), sys.argv[3]
        old.worker(folder, k, mode, Auto if mode in ("auto", "global") else old.Plan)
