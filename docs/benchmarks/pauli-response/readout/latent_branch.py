"""Test coherent rotations against stochastic flips using syndrome contrast."""

import csv
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import numpy as np
from scipy.stats import binom
from joint import physical
from latent import pack
from latent_audit import fourier, line
from latent_compare import project
from latent_diagnosis import fixture
from latent_recovery import completion

HALF = np.pi / 2
A = 0.12
Q = np.sin(A / 2) ** 2
CASES = {
    "coherent": (A, 0, 0.01, HALF, 0, 0),
    "stochastic": (0, Q, 0.01, HALF, 0, 0),
    "negative": (-A, 0, 0.01, HALF, 0, 0),
    "noise_drift": (0, Q, 0.015, HALF, 0, 0),
    "magnitude_error": (0, Q, 0.01, HALF + A, 0, 0),
    "offset_error": (0, Q, 0.01, HALF, A, 0),
    "both_errors_signal": (A, 0, 0.01, HALF + A, -A, 0),
    "toggle_error": (0, Q, 0.01, HALF, 0, 2 * A),
}


def invoke(exe, n, gates, j, seed):
    with tempfile.TemporaryDirectory() as d:
        g, p = [Path(d) / name for name in ("g", "p")]
        g.write_text("\n".join([str(n), "Z0", *gates]))
        np.savetxt(p, list(CASES.values()))
        lines = subprocess.check_output(
            [exe, g, str(len(gates) + 2), "branch", str(j), str(seed), p], text=True
        ).splitlines()
    checks, probs, contrast, *data = map(json.loads, lines)
    return (
        [pack(x) for x in checks],
        np.array(probs),
        contrast,
        np.array(data).reshape(len(CASES), 64, 3),
    )


def dense(n, gates, theta, alpha, flip, actual, extra, toggle=False):
    seq = gates.copy()
    if toggle:
        seq.extend([f"S {flip}", f"S {flip}"])
    seq.append(line(len(gates), 1 << flip))
    if toggle:
        seq.extend([f"S {flip}", f"S {flip}"])
    seq.append(line(len(gates) + 1, 1 << flip))
    v = physical(
        n, seq, [[i] for i in range(n)], [0.78] * len(gates) + [theta, alpha], actual
    )
    return (1 - extra) * v + extra * v[np.arange(len(v)) ^ (1 << flip)]


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width trial case strategy contrast predicted observed power detected positive negative max_error".split()
    )
    size = 2048
    hi = int(binom.isf(0.005, size, 0.5))
    for n, h, reps in [(12, 4, 4), (128, 12, 12)]:
        for trial in range(reps):
            rng = random.Random(37000 + n * 100 + trial)
            _, cols, _, _ = fixture(rng, n)
            cols = cols[: n - h]
            chk = completion(cols, n)[n - h :]
            j = rng.choice([i for i in range(n) if project(1 << i, chk)])
            gates = [line(i, x) for i, x in enumerate(cols)]
            checks, p, contrast, values = invoke(
                exe, n, gates, j, 37001 + n * 1000000 + trial * 10000
            )
            shift = np.arange(len(p)) ^ project(1 << j, checks)
            score = np.where(
                (p > p[shift]) | ((p == p[shift]) & (np.arange(len(p)) < shift)), 1, -1
            )
            err = max(abs(p - fourier(checks, 0, 0.01)))
            err = max(err, abs(score @ p - contrast))
            if n == 12:
                fullscore = np.array([score[project(i, checks)] for i in range(1 << n)])
                err = max(
                    err,
                    max(
                        abs(
                            dense(n, gates, A, 0, j, 0.01, 0)
                            - dense(n, gates, 0, 0, j, 0.01, Q)
                        )
                    ),
                )
            for (name, (theta, q, actual, mag, offset, toggle)), data in zip(
                CASES.items(), values
            ):
                scale = (score @ fourier(checks, 0, actual)) * (1 - 2 * q)
                arms = [
                    (False, offset - mag),
                    (False, offset + mag),
                    (True, offset - mag + toggle),
                ]
                expected = []
                for t, alpha in arms:
                    mu = scale * np.cos((-theta if t else theta) + alpha)
                    if n == 12:
                        err = max(
                            err,
                            abs(
                                mu
                                - fullscore
                                @ dense(n, gates, theta, alpha, j, actual, q, t)
                            ),
                        )
                    expected.append(mu)
                assert err < 1e-11
                signals = [
                    expected[0],
                    (expected[0] - expected[1]) / 2,
                    (expected[0] - expected[2]) / 2,
                ]
                for k, strategy in enumerate(
                    ["single", "reverse_probe", "reverse_suspect"]
                ):
                    mu = signals[k]
                    p1 = (1 + mu) / 2
                    x = data[:, k]
                    pos = (x > hi).sum()
                    neg = (x < size - hi).sum()
                    power = binom.sf(hi, size, p1) + binom.cdf(size - hi - 1, size, p1)
                    for v, m, b in [(pos + neg, 64, power), (x.sum(), 64 * size, p1)]:
                        assert min(binom.cdf(v, m, b), binom.sf(v - 1, m, b)) > 1e-9
                    out.writerow(
                        [
                            n,
                            trial,
                            name,
                            strategy,
                            contrast,
                            mu,
                            2 * x.mean() / size - 1,
                            power,
                            pos + neg,
                            pos,
                            neg,
                            err,
                        ]
                    )


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
