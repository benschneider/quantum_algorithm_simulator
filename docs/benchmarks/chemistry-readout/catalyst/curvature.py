"""Bounded, matrix-free searches for energy descent at a stationary state."""

import csv
import sys
import tempfile

import numpy as np
from convergence import angles, bridge


def fixture(n, seed, family):
    # e0 is exactly stationary. Hide the other eigenvectors with a reflection.
    v = np.random.default_rng(seed).normal(size=n)
    v[0] = 0
    v /= np.linalg.norm(v)
    v[1] -= 1.0
    v /= np.linalg.norm(v)
    spectrum = np.linspace(0.01, 1.0, n)
    spectrum[0] = 0.0
    if family == "flat":
        spectrum[:] = 0.0
        spectrum[1] = -1.0
    elif family == "broad":
        spectrum[1] = -0.25
    elif family == "shallow":
        spectrum[1] = -0.001
    elif family == "degenerate":
        spectrum[1] = 0.0
    elif family != "ground":
        raise ValueError(family)

    def rotate(x):
        return x - 2 * (x @ v) * v

    def apply(x):
        return rotate(spectrum * rotate(x))

    return apply, spectrum.min()


def probe(tree, apply, x, budget, seed, method):
    """Consume <=budget trial products plus baseline and verification."""
    rng = np.random.default_rng(seed)
    hx = apply(x)
    e = x @ hx
    assert np.linalg.norm(hx - e * x) < 1e-12
    q = np.empty((len(x), budget))
    hq = np.empty_like(q)
    y = rng.normal(size=len(x))
    for i in range(budget):
        for _ in range(2):
            y -= x * (x @ y)
            y -= q[:, :i] @ (q[:, :i].T @ y)
        norm = np.linalg.norm(y)
        if norm < 1e-12:
            q = q[:, :i]
            hq = hq[:, :i]
            break
        q[:, i] = y / norm
        hq[:, i] = apply(q[:, i])
        y = hq[:, i].copy() if method == "krylov" else rng.normal(size=len(x))
    assert q.shape[1] > 0
    m = q.T @ hq
    value, vec = np.linalg.eigh((m + m.T) * 0.5)
    trial = q @ vec[:, 0]
    # Independently evaluate the trial via the Quantsim ideal state.
    target = tree.state(angles(trial))
    ht = apply(target)
    score = (target @ ht) / (target @ target)
    assert abs(score - value[0]) < 1e-12
    accepted = score < e - 1e-10
    return min(e, score) if accepted else e, int(accepted), q.shape[1] + 2


def run(tree):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "n",
            "seed",
            "family",
            "budget",
            "method",
            "exact",
            "energy",
            "accepted",
            "products",
        ]
    )
    for n in (128, 512):
        x = tree.state(np.zeros(n - 1))
        for seed in (311, 312, 313, 314, 315):
            for family in ("flat", "broad", "shallow", "ground", "degenerate"):
                apply, exact = fixture(n, seed, family)
                for budget in (2, 8, 16, 32):
                    for method in ("random", "krylov"):
                        result = probe(tree, apply, x, budget, seed + 1000, method)
                        energy, accepted, calls = result
                        assert exact - 1e-12 <= energy <= 0 and calls <= budget + 2
                        if exact == 0:
                            assert not accepted
                        out.writerow([n, seed, family, budget, method, exact, *result])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(bridge(tmp))
