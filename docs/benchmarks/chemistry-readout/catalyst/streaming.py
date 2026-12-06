"""Compare bounded real eigensolver probes with a stored Krylov basis."""

import csv
import sys
import tempfile
import numpy as np
from curvature import angles, bridge, fixture
from restart import METHODS as RESTART

TOL = 1e-10


def stored(apply, y, budget, tolerance=None):
    q = np.empty((len(y), budget), order="F")
    hq = np.empty_like(q)
    t = np.zeros((budget, budget)) if tolerance is not None else None
    for i in range(budget):
        for _ in range(2):
            y = y - q[:, :i] @ (q[:, :i].T @ y)
        norm = np.linalg.norm(y)
        if norm < 1e-13:
            q = q[:, :i]
            hq = hq[:, :i]
            break
        q[:, i] = y / norm
        y = apply(q[:, i])
        hq[:, i] = y
        if tolerance is not None:
            basis = q[:, : i + 1]
            c = basis.T @ y
            t[: i + 1, i] = c
            t[i, : i + 1] = c
            _, vec = np.linalg.eigh(t[: i + 1, : i + 1])
            if np.linalg.norm(y - basis @ c) * abs(vec[-1, 0]) <= tolerance:
                q = basis
                hq = hq[:, : i + 1]
                break
    m = q.T @ hq
    _, u = np.linalg.eigh((m + m.T) * 0.5)
    return q @ u[:, 0]


def local(apply, y, budget):
    """One-vector locally optimal search in span(current, residual, previous direction)."""
    x = y / np.linalg.norm(y)
    h = apply(x)
    p = hp = None
    for _ in range(1, budget):
        r = h - (x @ h) * x
        for _ in range(2):
            r -= (r @ x) * x
            if p is not None:
                r -= (r @ p) * p
        norm = np.linalg.norm(r)
        if norm < 1e-13:
            break
        r /= norm
        hr = apply(r)
        vec = [x, r]
        img = [h, hr]
        if p is not None:
            vec.append(p)
            img.append(hp)
        m = np.array([[a @ b for b in img] for a in vec])
        _, e = np.linalg.eigh((m + m.T) * 0.5)
        u = e[:, 0]
        p = u[1] * r + (u[2] * p if len(u) == 3 else 0.0)
        hp = u[1] * hr + (u[2] * hp if len(u) == 3 else 0.0)
        x = u[0] * x + p
        h = u[0] * h + hp
        norm = np.linalg.norm(x)
        x /= norm
        h /= norm
        for _ in range(2):
            b = x @ p
            p -= b * x
            hp -= b * h
        norm = np.linalg.norm(p)
        if norm < 1e-12:
            p = hp = None
        else:
            p /= norm
            hp /= norm
    return x


def pivot(apply, y, budget):
    """Lanczos with a normalized Schur-complement direction; stop on first witness."""
    q = y / np.linalg.norm(y)
    old = np.zeros_like(q)
    p = np.zeros_like(q)
    prev = beta = 0.0
    for i in range(budget):
        h = apply(q)
        alpha = q @ h
        if i:
            cross = p @ h
            m = np.array([[prev, cross], [cross, alpha]])
            vals, u = np.linalg.eigh(m)
            if vals[0] < -TOL:
                return u[0, 0] * p + u[1, 0] * q
            den = np.hypot(prev + TOL, cross)
            if den != 0:
                a, b = (prev + TOL) / den, -cross / den
                p = a * q + b * p
                norm = np.linalg.norm(p)
                if norm < 1e-13:
                    return q
                p /= norm
                prev = (a * a * alpha + 2 * a * b * cross + b * b * prev) / norm**2
            else:
                p = q
                prev = alpha
        else:
            if alpha < -TOL:
                return q
            p = q
            prev = alpha
        r = h - alpha * q - beta * old
        beta = np.linalg.norm(r)
        if beta < 1e-13:
            break
        old = q
        q = r / beta
    return p


METHODS = {"stored": stored, "local": local, "pivot": pivot, **RESTART}


def probe(tree, apply, seed, budget, method, n, blind=False):
    calls = 0
    x = np.zeros(n)
    x[0] = 1.0
    e = x @ apply(x)

    def projected(v):
        nonlocal calls
        calls += 1
        z = v.copy()
        z[0] = 0
        h = apply(z) - e * z
        h[0] = 0
        return h

    y = np.random.default_rng(seed).normal(size=n)
    y[0] = 0.0
    if blind:
        y[1] = 0.0
    candidate = METHODS[method](projected, y, budget)
    v = tree.state(angles(candidate))
    assert np.linalg.norm(v - candidate / np.linalg.norm(candidate)) < 1e-11
    h = apply(v)
    energy = v @ h / (v @ v)
    assert np.isfinite(energy) and calls <= budget
    return (energy if energy < e - TOL else e), calls + 2


def cases():
    for n in (128, 512):
        for seed in range(311, 316):
            for fam in ("flat", "broad", "shallow", "ground", "degenerate"):
                yield n, seed, fam, *fixture(n, seed, fam)
            # Separated outliers provoke loss of orthogonality in short recurrences.
            for fam in ("outliers", "blind", "border", "tiny", "zero"):
                spec = np.linspace(0.01, 1.0, n)
                spec[0] = 0.0
                spec[1] = -0.001
                if fam == "outliers":
                    spec[-4:] = [4, 20, 100, 500]
                if fam == "blind":
                    spec[1] = -0.25
                if fam == "border":
                    spec[1] = -TOL * 0.99
                if fam == "tiny":
                    spec[1] = -TOL * 1.01
                if fam == "zero":
                    spec[:] = 0
                yield n, seed, fam, lambda x, s=spec: s * x, spec.min()


def run(tree):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        ["n", "seed", "family", "budget", "method", "exact", "energy", "products"]
    )
    for n, seed, fam, op, exact in cases():
        for budget in (2, 8, 16, 32, 64):
            for method in METHODS:
                value, calls = probe(
                    tree, op, seed + 1000, budget, method, n, fam == "blind"
                )
                assert exact - 1e-12 <= value <= 0
                if fam in ("ground", "degenerate", "zero", "blind", "border"):
                    assert value == 0
                out.writerow([n, seed, fam, budget, method, exact, value, calls])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(bridge(tmp))
