"""One adjustable Pauli interaction before the fixed CZ layer of the 23-orbital trial."""

from pathlib import Path
from time import perf_counter as clock
import sys
import json
import os
import subprocess
import numpy as np
from scipy.linalg import block_diag
from manganese_auto import Auto, old, encode

DIMS = old.DIMS[23]
CASES = {"original": (0, 3), "physical": (6, 0)}


def frames():
    x = old.frames(23)
    theta = np.random.default_rng(281).uniform(-np.pi, np.pi, len(x))
    theta[:4] = [0, np.pi, np.pi / 2, -np.pi / 2]
    return np.column_stack([x, theta])


def encoding(case):
    n, gates, addr, mix = encode(DIMS)
    pos = np.flatnonzero(gates[:, 2] == 2**64 - 1)[0]
    y, z = CASES[case]
    gate = np.array([[1 << y, (1 << y) | (1 << z), len(mix)]], dtype="u8")
    return (
        n,
        np.vstack([gates[:pos], gate, gates[pos:]]),
        addr,
        block_diag(mix, np.ones((1, 1))),
    )


class Rotated:
    def __init__(self, h, case):
        self.h = h
        n, _, addr, _ = encode(DIMS)
        lookup = np.full(1 << n, -1)
        lookup[addr] = np.arange(len(addr))
        y, z = CASES[case]
        j = addr ^ (1 << y)
        self.idx = lookup[j]
        self.sign = (1 - 2 * (((j >> y) ^ (j >> z)) & 1).astype(float)) * (
            self.idx >= 0
        )

    def __matmul__(self, x):
        c, s = np.cos(self.theta / 2), np.sin(self.theta / 2)
        jx = self.sign * x[self.idx]
        hv = self.h @ (c * x + s * jx)
        self.grad = (c * jx - s * x) @ hv
        return c * hv - s * self.sign * hv[self.idx]


class Direct(old.Plan):
    def __init__(self, folder, case):
        super().__init__(folder, 23, "direct")
        self.h = Rotated(self.h, case)
        self.info = []

    def direct(self, p):
        self.h.theta = p[-1]
        v, g = super().direct(p[:-1])
        return v, np.r_[g, self.h.grad]


def worker(folder, case, mode):
    ts = frames()
    start = clock()
    a = (
        Auto(folder, 23, "auto", encoded=encoding(case))
        if mode == "auto"
        else Direct(folder, case)
    )
    setup = 1000 * (clock() - start)
    outputs = [np.r_[v, g].tolist() for v, g in map(a.direct, ts)]
    start = clock()
    for _ in range(6):
        for t in ts:
            a.direct(t)
    warm = 1e6 * (clock() - start) / (6 * len(ts))
    info = list(map(int, a.info))
    print(
        json.dumps(
            [
                dict(
                    case=case,
                    mode=mode,
                    setup_ms=setup,
                    warm_us=warm,
                    rss_MiB=old.rss(),
                    coefficients=info[0] if info else "",
                    local_responses=info[1] if info else "",
                ),
                outputs,
            ]
        )
    )
    a.close()


def reference(folder, case):
    from pyscf import fci, lib
    from manganese_plan_check import prepare

    lib.num_threads(1)
    f = np.load(folder / "23-audit.npz")
    op, ix, off = f["op"], f["addr"], float(f["off"])
    n, _, addr, _ = encode(DIMS)
    y, z = CASES[case]
    signs = old.signs(DIMS)
    alladdr = np.arange(1 << n)
    jsign = 1 - 2 * (((alladdr >> y) ^ (alladdr >> z)) & 1)
    ref = []
    min_norm = 1.0
    for t in frames():
        v, dv = prepare(DIMS, t[:-1])
        states = np.zeros((25, 1 << n))
        states[:, addr] = np.vstack([v, dv]) * signs
        # Forward scatter each source into the signed flipped destination.
        flipped = np.empty_like(states)
        flipped[:, alladdr ^ (1 << y)] = states * jsign
        c, s = np.cos(t[-1] / 2), np.sin(t[-1] / 2)
        after = (
            np.vstack([c * states + s * flipped, (c * flipped[0] - s * states[0]) / 2])[
                :, addr
            ]
            * signs
        )
        min_norm = min(min_norm, after[0] @ after[0])
        full = np.zeros(int(f["total"]))
        full[ix] = after[0]
        hv = (
            np.asarray(fci.direct_spin1.contract_2e(op, full, 23, (23, 19))).ravel()[ix]
            - off * after[0]
        )
        ref.append(np.r_[after[0] @ hv, 2 * after[1:] @ hv])
    if case == "physical":
        assert min_norm > 1 - 1e-12
    return np.array(ref), min_norm


def bench(folder):
    stats = []
    values = {}
    summary = []
    rows = []
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )
    for case in CASES:
        for rep in range(8):
            for mode in ["direct", "auto"] if rep % 2 else ["auto", "direct"]:
                r, x = json.loads(
                    subprocess.check_output(
                        [sys.executable, __file__, str(folder), case, mode], env=env
                    )
                )
                stats.append(dict(rep=rep, **r))
                assert np.array_equal(values.setdefault((case, mode), np.array(x)), x)
    for case in CASES:
        ref, norm = reference(folder, case)
        for mode in ["auto", "direct"]:
            err = abs(values[case, mode] - ref)
            assert err.shape == (32, 26) and err.max() < 1e-9
            rs = [r for r in stats if r["case"] == case and r["mode"] == mode]
            med = {
                k: np.median([r[k] for r in rs])
                for k in ["setup_ms", "warm_us", "rss_MiB"]
            }
            summary.append(
                dict(
                    case=case,
                    mode=mode,
                    **med,
                    min_valid_probability=norm,
                    max_centered_energy_Eh=err[:, 0].max(),
                    max_gradient_Eh_rad=err[:, 1:].max(),
                    max_bridge_Eh_rad=err[:, -1].max(),
                )
            )
        for i in range(32):
            for j in range(26):
                rows.append(
                    dict(
                        case=case,
                        frame=i,
                        component="centered_energy" if j == 0 else str(j - 1),
                        reference=ref[i, j],
                        auto=values[case, "auto"][i, j],
                        direct=values[case, "direct"][i, j],
                    )
                )
    for name, table in [("times", stats), ("values", rows), ("summary", summary)]:
        old.save(old.HERE / f"manganese_join_{name}.csv", table)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if len(sys.argv) == 2:
        bench(folder)
    else:
        worker(folder, *sys.argv[2:])
