"""Selected singlet configurations with at most one broken pair."""

import csv
import json
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
from time import perf_counter

import numpy as np
from pyscf import fci
from scipy.sparse import coo_matrix
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, eigsh
from excitation_phase import HERE, active_integrals, save
from variational import Tree
from water_cycle import build

sys.path.insert(0, str(HERE.parent))
from angle_workspace import AngleWorkspace  # noqa: E402

MODELS = {"NaH": ("Na 0 0 0; H 0 0 1.89", 0), "CuH": ("Cu 0 0 0; H 0 0 1.46", 9)}
BUDGETS = (1, 8, 32, 64)
METHODS = (
    "paired",
    "adaptive",
    "batch8",
    "frozen",
    "random",
    "diagonal",
    "all",
    "full",
    "singlet",
)
S = 2**-0.5


class Space:
    def __init__(self, h, v, k, broken=True, triplet=False):
        self.h, self.v, self.n, self.ne = h, v, len(h), (k, k)
        strings = fci.cistring.make_strings(range(len(h)), k)
        self.strings = strings
        self.d = len(strings)
        self.base = 0 if triplet else self.d
        self.sign = -1 if triplet else 1
        a, b = np.triu_indices(self.d, 1) if broken else (np.array([], int),) * 2
        mask = np.bitwise_count(strings[a] ^ strings[b]) == 2
        self.a, self.b = a[mask], b[mask]
        self.op = fci.direct_spin1.absorb_h1e(h, v, self.n, self.ne, 0.5)
        self.diag = fci.direct_spin1.make_hdiag(h, v, self.n, self.ne).reshape(
            self.d, self.d
        )

    def apply(self, x):
        return np.asarray(fci.direct_spin1.contract_2e(self.op, x, self.n, self.ne))

    def expand(self, x, ids):
        a, b = self.a[ids], self.b[ids]
        y = np.diag(x[: self.d]) if self.base else np.zeros((self.d, self.d))
        y[a, b] = S * x[self.base :]
        y[b, a] = self.sign * y[a, b]
        return y

    def project(self, y, ids):
        a, b = self.a[ids], self.b[ids]
        return np.r_[y.diagonal()[: self.base], S * (y[a, b] + self.sign * y[b, a])]

    def matrix(self, ids):
        # Select determinant rows through pspace's diagonal ordering.
        # All selected entries retain their true diagonals.
        d = self.d
        a, b = self.a[ids], self.b[ids]
        addr = np.r_[np.arange(self.base) * (d + 1), a * d + b, b * d + a]
        priority = np.full(d * d, np.inf)
        priority[addr] = self.diag.ravel()[addr]
        got, m = fci.direct_spin1.pspace(
            self.h, self.v, self.n, self.ne, hdiag=priority, np=len(addr)
        )
        inv = np.full(d * d, -1, int)
        inv[got] = np.arange(len(got))
        idx = inv[addr]
        assert min(idx) >= 0
        m = m[np.ix_(idx, idx)]
        d = self.base
        n = d + len(ids)
        m[d:n, :] = (m[d:n, :] + self.sign * m[n:, :]) * S
        m[:n, d:n] = (m[:n, d:n] + self.sign * m[:n, n:]) * S
        return m[:n, :n]

    def candidate_diag(self):
        # The spin-swapped determinant contributes its exchange integral.
        xor = self.strings[self.a] ^ self.strings[self.b]
        i = np.log2(xor & -xor).astype(int)
        j = np.log2(xor - (1 << i)).astype(int)
        return self.diag[self.a, self.b] + self.sign * self.v[i, j, i, j]


def spin_square(space):
    # S- S+ = S² in Ms=0. Alpha creation follows beta annihilation.
    k = space.ne[0]
    aa = fci.cistring.make_strings(range(space.n), k + 1)
    bb = fci.cistring.make_strings(range(space.n), k - 1)
    a, b = np.meshgrid(space.strings, space.strings, indexing="ij")
    rows, cols, signs = [], [], []
    for i in range(space.n):
        bit = 1 << i
        ix = (~a & b & bit) != 0
        rows.append(
            np.searchsorted(aa, a[ix] ^ bit) * len(bb)
            + np.searchsorted(bb, b[ix] ^ bit)
        )
        cols.append(np.flatnonzero(ix))
        parity = (np.bitwise_count((a[ix] ^ b[ix]) & (bit - 1)) + k) % 2
        signs.append(1.0 - 2.0 * parity)
    up = coo_matrix(
        (np.concatenate(signs), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(aa) * len(bb), space.d**2),
    ).tocsr()
    return up.T @ up


def gains(delta, c):
    # Exact lowering in span{current ground state, one orthogonal candidate}.
    half = delta / 2
    r = np.hypot(half, c)
    out = r - half
    np.divide(c * c, r + half, out=out, where=(half > 0))
    return out


def replay(tree, x):
    if len(x) == 1:
        return tree.state(np.empty(0))
    workspace = AngleWorkspace(len(x))
    workspace.frame(x)
    y = tree.state(workspace.angles)[: len(x)]
    assert np.linalg.norm(x - y) < 1e-12
    return y


def solve(m, tree):
    e, x = eigh(m, subset_by_index=[0, 0], check_finite=False)
    return float(e[0]), replay(tree, x[:, 0])


def lowest(apply, n, seed):
    op = LinearOperator((n, n), matvec=apply, dtype=np.float64)
    e, x = eigsh(
        op, k=1, which="SA", tol=1e-12, v0=np.random.default_rng(seed).normal(size=n)
    )
    return float(e[0]), x[:, 0]


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        2**20 if sys.platform == "darwin" else 1024
    )


def worker(folder, name, method, rep, bridge):
    label = method
    triplet = method.startswith("triplet_")
    method = method.removeprefix("triplet_")
    tree = Tree(bridge)
    with np.load(folder / (name + ".npz")) as data:
        h, v, k, core = data["h"], data["v"], int(data["k"]), float(data["core"])
    floor = peak()
    t = perf_counter()
    checkpoints = []
    trace = []

    def record(ids, e, x, spent=0):
        elapsed = (perf_counter() - t - spent) * 1000
        checkpoints.append(
            (
                ids.copy(),
                e,
                x,
                dict(
                    model=name,
                    method=label,
                    rep=rep,
                    added=len(ids) if method not in ("full", "singlet") else "",
                    dimension=len(x),
                    total_Eh=e + core,
                    ms=elapsed,
                    peak_MiB=peak(),
                    initial_peak_MiB=floor,
                ),
            )
        )

    if method == "singlet":
        space = Space(h, v, k, False)
        ss = spin_square(space)

        def penalized(x):
            return space.apply(x.reshape(space.d, space.d)).ravel() + 0.25 * (ss @ x)

        e, x = lowest(penalized, space.d**2, 78 + rep)
        record([], e, x)
    elif method == "full":
        solver = fci.direct_spin1.FCI()
        solver.conv_tol = 1e-13
        solver.max_space = 40
        solver.max_cycle = 150
        e, x = solver.kernel(h, v, len(h), (k, k))
        assert solver.converged
        record([], float(e), np.asarray(x).ravel())
        space = Space(h, v, k, False)
    else:
        space = Space(h, v, k, method != "paired", triplet)
        ids = []
        if method == "all":
            ids = list(range(len(space.a)))

            def apply(x):
                return space.project(space.apply(space.expand(x, ids)), ids)

            e, x = lowest(apply, space.base + len(ids), 78 + rep)
            record(ids, e, replay(tree, x))
        elif method in ("random", "diagonal"):
            order = (
                np.random.default_rng(870 + rep).permutation(len(space.a))
                if method == "random"
                else np.argsort(space.candidate_diag(), kind="stable")
            )
            spent = 0
            for budget in BUDGETS:
                start = perf_counter()
                ids = order[:budget].tolist()
                e, x = solve(space.matrix(ids), tree)
                record(ids, e, x, spent)
                spent += perf_counter() - start
        else:
            if triplet:
                ids = [int(space.candidate_diag().argmin())]
            e, x = solve(space.matrix(ids), tree)
            if triplet:
                record(ids, e, x)
                trace.append((0, np.array(ids), [0.0], [0.0], ""))
            if method == "paired":
                record(ids, e, x)
            else:
                diag = space.candidate_diag()
                block = {"adaptive": 1, "batch8": 8, "frozen": 64}[method]
                spent = 0
                while len(ids) < 64:
                    y = space.apply(space.expand(x, ids))
                    r = S * (y[space.a, space.b] + space.sign * y[space.b, space.a])
                    score = gains(diag - e, r)
                    score[ids] = -np.inf
                    order = np.argsort(-score, kind="stable")[
                        : min(block - len(ids) % block, 64 - len(ids))
                    ]
                    old = len(ids)
                    base = e
                    ids.extend(order.tolist())
                    for size in BUDGETS:
                        if old < size < len(ids):
                            start = perf_counter()
                            ee, xx = solve(space.matrix(ids[:size]), tree)
                            record(ids[:size], ee, xx, spent)
                            spent += perf_counter() - start
                    e, x = solve(space.matrix(ids), tree)
                    assert e <= base - score[order[0]] + 1e-10
                    if len(ids) in BUDGETS:
                        record(ids, e, x, spent)
                    trace.append((old, order, r[order], score[order], base - e))

    # All checks below are outside time and RSS measurements.
    rows = []
    for ids, e, x, row in checkpoints:
        if method in ("full", "singlet"):
            y = x.reshape(space.d, space.d)
            hx = space.apply(y).ravel()
        else:
            y = space.expand(x, ids)
            hx = space.project(space.apply(y), ids)
        row["residual_Eh"] = float(np.linalg.norm(hx - e * x))
        row["rayleigh_error_Eh"] = abs(float(x @ hx) - e)
        assert row["residual_Eh"] < (1e-6 if method == "full" else 1e-8)
        assert row["rayleigh_error_Eh"] < 1e-9
        ss = fci.spin_op.spin_square(y, len(h), (k, k))[0]
        row["spin_square"] = float(ss)
        assert (
            abs(ss - (2 if triplet or (method == "full" and name == "CuH") else 0))
            < 1e-8
        )
        rows.append(row)
    if rep == 0:
        if method == "adaptive":
            for chunk in np.array_split(np.arange(len(space.a)), 32):
                m = space.matrix(chunk)
                np.testing.assert_allclose(
                    m.diagonal()[space.base :],
                    space.candidate_diag()[chunk],
                    rtol=0,
                    atol=1e-10,
                )
    picks = []
    if rep == 0:
        for old, order, r, score, gain in trace:
            for j, q in enumerate(order):
                a, b = int(space.strings[space.a[q]]), int(space.strings[space.b[q]])
                picks.append(
                    dict(
                        model=name,
                        method=label,
                        rank=old + j + 1,
                        scored_after=old,
                        doubled_mask=a & b,
                        single_mask=a ^ b,
                        coupling_Eh=abs(r[j]),
                        predicted_gain_Eh=score[j],
                        gain_for_block_Eh=gain if j == 0 else "",
                    )
                )
    print(json.dumps([rows, picks]))


def methods(name):
    return METHODS + (
        tuple(
            "triplet_" + m
            for m in ("adaptive", "batch8", "frozen", "diagonal", "random", "all")
        )
        if name == "CuH"
        else ()
    )


def run(folder, bridge):
    times = []
    picks = []
    with open(HERE / "excitation_phase_models.csv") as f:
        old = {r["model"]: r for r in csv.DictReader(f)}
    for name, args in MODELS.items():
        n, k, h, v, core = active_integrals(*args)
        assert (n, k) == (10, 6)
        np.savez(folder / (name + ".npz"), h=h, v=v, k=k, core=core)
    jobs = [
        (name, m, i)
        for name in MODELS
        for m in methods(name)
        for i in range(5 if m.endswith("random") else 3)
    ]
    np.random.default_rng(827).shuffle(jobs)
    for name, m, i in jobs:
        rows, trace = json.loads(
            subprocess.check_output(
                [sys.executable, __file__, "worker", folder, name, m, str(i), bridge]
            )
        )
        times.extend(rows)
        picks.extend(trace)
        print(name, m, i, rows[-1]["total_Eh"], rows[-1]["ms"], flush=True)
    summary = []
    for name in MODELS:
        rr = [r for r in times if r["model"] == name]

        def energy(method):
            a = [r["total_Eh"] for r in rr if r["method"] == method]
            assert np.ptp(a) < 1e-9
            return np.median(a)

        paired, full, ceiling = map(energy, ("paired", "full", "all"))
        for m, val in [("paired", paired), ("full", full)]:
            assert abs(val - float(old[name][m + "_Eh"])) < 1e-9
        for r in rr:
            e = r["total_Eh"]
            if r["method"].startswith("triplet_"):
                assert e >= energy("triplet_all") - 1e-9
            elif r["method"] not in ("full", "singlet"):
                assert ceiling - 1e-9 <= e <= paired + 1e-9
            r.update(
                remaining_mEh=1000 * (e - full),
                singlet_closed_pct=100 * (paired - e) / (paired - energy("singlet"))
                if abs(r["spin_square"]) < 1e-8
                else "",
                closed_pct=100 * (paired - e) / (paired - full),
            )
        for m in methods(name):
            subset = [r for r in rr if r["method"] == m]
            for rep in {r["rep"] for r in subset}:
                es = [r["total_Eh"] for r in subset if r["rep"] == rep]
                assert np.all(np.diff(es) <= 1e-9)
            for b in sorted({r["added"] for r in subset}):
                group = [r for r in subset if r["added"] == b]
                row = dict(
                    model=name,
                    method=m,
                    added=b,
                    dimension=group[0]["dimension"],
                    repeats=len(group),
                )
                for key in (
                    "total_Eh",
                    "remaining_mEh",
                    "closed_pct",
                    "ms",
                    "peak_MiB",
                    "initial_peak_MiB",
                ):
                    row[key] = np.median([r[key] for r in group])
                row["singlet_closed_pct"] = (
                    np.median([r["singlet_closed_pct"] for r in group])
                    if group[0]["singlet_closed_pct"] != ""
                    else ""
                )
                pct = [r["closed_pct"] for r in group]
                row.update(min_pct=min(pct), max_pct=max(pct))
                summary.append(row)
    save("broken_pair.csv", summary)
    save("broken_pair_runs.csv", times)
    save("broken_pair_order.csv", picks)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "worker":
        worker(
            Path(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]
        )
    else:
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            bridge = (
                Path(sys.argv[1]).resolve()
                if len(sys.argv) > 1
                else build(
                    folder, HERE / "pullback.rs", rustc_args=("--crate-type=cdylib",)
                )
            )
            run(folder, bridge)
