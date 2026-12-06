"""Energy and all derivatives for repeated Pauli interactions preserving the encoding."""

import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter as clock

import numpy as np
from scipy.linalg import block_diag
from manganese_auto import Auto, encode, old

# Dimension of the flipped register is even, so flipping its low bit
# never sends a valid coordinate outside the chosen sector.
MODELS = {"Be": ((5, 10), 1, 0), "H2O": ((4, 7, 7), 0, 1), "23": (old.DIMS[23], 2, 0)}
COUNTS = (1, 4, 16, 28, 112)


def setup(key, count, mixed=False):
    dims, target, control = MODELS[key]
    n, gates, addr, mix = encode(dims)
    widths = [(d - 1).bit_length() for d in dims]
    x = 1 << sum(widths[:target])
    strings = [
        x | (a << sum(widths[:control])) | (b * 2 * x)
        for b in range(1 << (widths[target] - 1))
        for a in range(1, 1 << widths[control])
    ]
    zs = [strings[j % len(strings)] for j in range(count)]
    xs = [x] * count
    if mixed:
        assert dims[target] == 1 << widths[target]
        rng = np.random.default_rng(120)
        for i in range(count):
            f = int(rng.integers(1, dims[target]))
            if i < 2:
                f = 1 << i
            axes = [z for z in range(dims[target]) if (z & f).bit_count() % 2]
            xs[i] = x * f
            zs[i] = x * int(rng.choice(axes)) | (
                int(rng.integers(1, 1 << widths[control])) << sum(widths[:control])
            )
    if mixed == "double":
        assert key == "23"
        # Alternate the interacting pairs of three-bit registers.
        for i in range(1, count, 2):
            xs[i] <<= 3
            zs[i] <<= 3
    pos = np.flatnonzero(gates[:, 2] == 2**64 - 1)[0]
    series = np.array([(xs[j], z, len(mix) + j) for j, z in enumerate(zs)], dtype="u8")
    encoded = (
        n,
        np.vstack([gates[:pos], series, gates[pos:]]),
        addr,
        block_diag(mix, np.eye(count)),
    )
    rng = np.random.default_rng(910)
    frames = rng.uniform(-np.pi, np.pi, (32, mix.shape[1] + max(COUNTS)))[
        :, : mix.shape[1] + count
    ].copy()
    frames[:4] = np.array([0, np.pi, np.pi / 2, -np.pi / 2])[:, None]
    return encoded, frames, xs, zs


def worker(folder, key, count, mixed=False):
    encoded, frames, _, _ = setup(key, count, mixed)
    start = clock()
    a = Auto(folder, key, "auto", encoded=encoded)
    elapsed = clock() - start
    outputs = np.array([np.r_[v, g] for v, g in map(a.direct, frames)])
    start = clock()
    for _ in range(6):
        for p in frames:
            a.direct(p)
    warm = (clock() - start) / 192
    print(
        json.dumps(
            [
                dict(
                    model=key,
                    rotations=count,
                    setup_ms=elapsed * 1e3,
                    warm_us=warm * 1e6,
                    rss_MiB=old.rss(),
                    coefficients=int(a.info[0]),
                    responses=int(a.info[1]),
                ),
                outputs.tolist(),
            ]
        )
    )
    a.close()


def operator(folder, key):
    from pyscf import fci
    from element_transfer import integrals, models

    if key == "23":
        with np.load(folder / "23-audit.npz") as f:
            ix, off, op, total = f["addr"], float(f["off"]), f["op"], int(f["total"])

        def apply(v):
            full = np.zeros(total)
            full[ix] = v
            return (
                np.asarray(
                    fci.direct_spin1.contract_2e(op, full, 23, (23, 19))
                ).ravel()[ix]
                - off * v
            )
    else:
        atom = "Be 0 0 0" if key == "Be" else models()[1][1]
        op, t, k, ne, _ = integrals(folder, key, atom, MODELS[key][0])

        def apply(v):
            return (
                t.T @ np.asarray(fci.direct_spin1.contract_2e(op, t @ v, k, ne)).ravel()
            )

    return apply


def reference(key, count, apply, mixed=False):
    from manganese_plan_check import prepare

    dims = MODELS[key][0]
    encoded, frames, xs, zs = setup(key, count, mixed)
    addr = encoded[2]
    ix = {int(a): i for i, a in enumerate(addr)}
    dest = {x: np.array([ix[int(a) ^ x] for a in addr]) for x in set(xs)}
    signs = np.array(
        [[(-1.0) ** ((int(a) & z).bit_count() % 2) for a in addr] for z in zs]
    )
    rank = int(np.linalg.matrix_rank(signs))
    cz = old.signs(dims)

    def flip(v, i):
        out = np.empty_like(v)
        out[dest[xs[i]]] = (-1.0) ** ((xs[i] & zs[i]).bit_count() // 2) * v * signs[i]
        return out

    result = []
    for p in frames:
        state, jac = prepare(dims, p[:-count])
        state = state * cz
        c, s = np.cos(p[-count:] / 2), np.sin(p[-count:] / 2)
        history = []
        for i in range(count):
            state = c[i] * state + s[i] * flip(state, i)
            history.append(state)
        assert abs(state @ state - 1) < 1e-12
        adj = cz * apply(cz * state)
        energy = adj @ state
        g = np.empty(count)
        for i in reversed(range(count)):
            g[i] = adj @ flip(history[i], i)
            adj = c[i] * adj - s[i] * flip(adj, i)
        result.append(np.r_[energy, 2 * jac @ (cz * adj), g])
    return np.array(result), rank


def bench(folder):
    stats, summary = [], []
    for key in MODELS:
        apply = operator(folder, key)
        runs = {n: [] for n in COUNTS}
        outputs = {}
        for rep in range(5):
            for n in COUNTS[rep:] + COUNTS[:rep]:
                r, y = json.loads(
                    subprocess.check_output(
                        [sys.executable, __file__, str(folder), key, str(n)]
                    )
                )
                assert np.array_equal(outputs.setdefault(n, np.array(y)), y)
                stats.append(dict(rep=rep, **r))
                runs[n].append(r)
        for n in COUNTS:
            ref, rank = reference(key, n, apply)
            assert ref.shape == outputs[n].shape
            err = abs(outputs[n] - ref)
            assert err.max() < 1e-10
            row = dict(runs[n][0])
            for k in ["setup_ms", "warm_us", "rss_MiB"]:
                row[k] = np.median([r[k] for r in runs[n]])
            summary.append(
                dict(
                    **row,
                    sign_rank=rank,
                    energies=len(err),
                    gradients=err[:, 1:].size,
                    max_energy_Eh=err[:, 0].max(),
                    max_gradient_Eh_rad=err[:, 1:].max(),
                )
            )
    old.save(old.HERE / "element_series_times.csv", stats)
    old.save(old.HERE / "element_series.csv", summary)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if len(sys.argv) == 2:
        bench(folder)
    else:
        worker(folder, sys.argv[2], int(sys.argv[3]))
