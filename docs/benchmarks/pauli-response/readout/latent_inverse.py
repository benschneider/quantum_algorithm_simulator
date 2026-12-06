"""Blind inverse Ising experiment with a persistent Quantsim likelihood worker."""

from contextlib import contextmanager
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter

import numpy as np
from scipy.optimize import minimize

from latent_ising import fixture, transfer, brute


def source(k):
    # Conditional law of the next pair of spins given the current pair.
    spins = np.array([[1, 1], [-1, 1], [1, -1], [-1, -1]], dtype=np.int8)
    rung = spins.prod(axis=1)
    tails = np.ones(4)
    kernels = []
    for j in reversed(range(1, len(k), 3)):
        t = np.exp((spins * k[j : j + 2]) @ spins.T + k[j + 2] * rung) * tails
        tails = t.sum(axis=1)
        kernels.append(t / tails[:, None])
        tails /= tails.sum()
    first = np.exp(k[0] * rung) * tails
    return spins, first / first.sum(), kernels[::-1]


def observe(k, edges, count, rng):
    spins, first, kernels = source(k)
    state = rng.choice(4, count, p=first)
    samples = [spins[state]]
    for t in kernels:
        u = rng.random(count)
        state = (u[:, None] >= np.cumsum(t, axis=1)[state, :3]).sum(axis=1)
        samples.append(spins[state])
    x = np.concatenate(samples, axis=1)
    return np.array([x[:, i] * x[:, j] for i, j in edges])


@contextmanager
def engine(exe, n):
    # Construct the known geometry independently of the data and true parameters.
    _, _, g, rows, _ = fixture(n, "positive")
    width = len(g)
    with tempfile.TemporaryDirectory() as d:
        path, r, p = [Path(d) / s for s in ("g", "rows", "empty")]
        path.write_text("\n".join([str(width), "Z0", *g]))
        r.write_text("".join(" ".join(map(str, row)) + "\n" for row in rows))
        p.touch()
        args = [exe, path, str(width), "condition", r, p, str(n - 1), "0", "stream"]
        with subprocess.Popen(
            args, stdin=subprocess.PIPE, stdout=subprocess.PIPE
        ) as proc:
            bases = json.loads(proc.stdout.readline())
            masks = {
                sum(w << (64 * i) for i, w in enumerate(words)): j
                for j, (words,) in enumerate(bases)
            }
            perm = [
                masks[sum(1 << i for i, r in enumerate(rows) if j in r)]
                for j in range(width - 1)
            ]

            def evaluate(k, method=None, observed=None):
                if method is not None:
                    order = " ".join(map(str, perm))
                    values = " ".join(map(str, k))
                    if observed is not None:
                        values += " " + " ".join(map(str, observed))
                    proc.stdin.write(f"{method}|{order}|{values}\n".encode())
                    proc.stdin.flush()
                    ns = int(proc.stdout.readline())
                    m = len(k)
                    if method in ("means", "step", "hessian", "box"):
                        length = (
                            1
                            + m
                            + {"means": 0, "step": m, "box": m + 2, "hessian": m * m}[
                                method
                            ]
                        )
                        data = np.frombuffer(proc.stdout.read(8 * length), dtype="<f8")
                        assert len(data) == length
                        z = data[0] + np.log(2) + np.logaddexp(k, -k).sum()
                        return z, data[1 : m + 1], data[1 + m :], ns
                    if method in ("precision", "solve"):
                        buf = proc.stdout.read(8 * (m + 1))
                        return np.frombuffer(buf, dtype="<f8"), ns
                    buf = proc.stdout.read(8 * m * m)
                    return np.frombuffer(buf, dtype="<f8").reshape(m, m), ns
                angles = np.r_[2 * np.arctan(np.exp(-k)), np.pi / 2]
                proc.stdin.write((" ".join(map(str, angles)) + "\n").encode())
                proc.stdin.flush()
                result = np.fromstring(proc.stdout.readline(), sep=" ")
                assert len(result) == 2 + width
                z = result[1] + np.log(2) + np.logaddexp(k, -k).sum()
                return z, result[2:][perm], result[0]

            yield evaluate
        assert proc.returncode == 0


def fit(evaluate, observed):
    elapsed = 0

    def loss(k):
        nonlocal elapsed
        z, means, ns = evaluate(k)
        elapsed += ns
        return z - k @ observed, means - observed

    start = perf_counter()
    x = np.zeros(len(observed))
    calls = 0
    for _ in range(10):
        result = minimize(
            loss,
            x,
            jac=True,
            method="L-BFGS-B",
            bounds=[(-3, 3)] * len(observed),
            options=dict(maxiter=1500, ftol=2e-15, gtol=1e-9, maxls=40),
        )
        calls += result.nfev
        x = result.x
        residual = max(abs(x - np.clip(x - result.jac, -3, 3)))
        if residual < 3e-7:
            break
    wall = perf_counter() - start
    assert residual < 3e-6, (residual, result.message)
    return result.x, calls, residual, elapsed / 1e6, wall * 1000


def fisher(evaluate, x):
    # Local sensitivity of each mean to each coupling.
    h = 1e-4
    mat = np.array(
        [
            (evaluate(x + d)[1] - evaluate(x - d)[1]) / (2 * h)
            for d in np.eye(len(x)) * h
        ]
    )
    assert np.max(abs(mat - mat.T)) < 1e-8
    return (mat + mat.T) / 2


def check(exe):
    n = 5
    edges, k, *_ = fixture(n, "random")
    _, first, kernels = source(k)
    p, z = brute(n, edges, k)
    indices = np.arange(len(p))
    law = first[indices % 4]
    for i, t in enumerate(kernels):
        law *= t[(indices >> (2 * i)) % 4, (indices >> (2 * i + 2)) % 4]
    assert max(abs(law - p)) < 1e-14
    with engine(exe, n) as evaluate:
        y, means, _ = evaluate(k)
        assert abs(y - z) < 1e-12
        h = 1e-5
        for i, delta in enumerate(np.eye(len(k)) * h):
            fd = (brute(n, edges, k + delta)[1] - brute(n, edges, k - delta)[1]) / (
                2 * h
            )
            assert abs(means[i] - fd) < 1e-9
        assert np.array_equal(means, evaluate(k)[1])
        features = np.array(
            [1 - 2 * (((indices >> i) ^ (indices >> j)) & 1) for i, j in edges]
        )
        centered = features - (features @ p)[:, None]
        assert np.max(abs(fisher(evaluate, k) - (centered * p) @ centered.T)) < 1e-8


def instance(n, edges, model, trial):
    seed = np.random.SeedSequence([37617, trial, int(model == "frustrated")])
    rng, train, test = map(np.random.default_rng, seed.spawn(3))
    truth = rng.uniform(0.4, 1.2, len(edges))
    if model == "frustrated":
        truth += 1
        truth[2::3] *= -1
        gauge = rng.choice([-1, 1], 2 * n)
        truth *= np.array([gauge[i] * gauge[j] for i, j in edges])
    else:
        truth *= rng.choice([-1, 1], len(edges))
    return truth, train, test


def run(exe):
    check(exe)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "model trial observations evaluations projected_grad native_ms wall_ms wrong_signs naive_wrong rmse max_error bounds kl_nats test_excess_nats uniform_kl naive_kl logz_error mean_error min_fisher predicted_rmse fisher_ms".split()
    )
    n = 80
    edges, *_ = fixture(n, "positive")
    with engine(exe, n) as evaluate:
        for model in ("random", "frustrated"):
            for trial in range(5):
                truth, train, test = instance(n, edges, model, trial)
                z, expected, _ = transfer(truth)
                data = observe(truth, edges, 32768, train)
                held = observe(truth, edges, 8192, test).mean(axis=1)

                def kl(x):
                    return transfer(x)[0] - z - (x - truth) @ expected

                for size in [64, 256, 1024, 4096, 32768, 0]:
                    obs = data[:, :size].mean(axis=1) if size else expected
                    x, calls, res, ns, wall = fit(evaluate, obs)
                    evmin = pred = fms = ""
                    if size == 32768:
                        start = perf_counter()
                        vals = np.linalg.eigvalsh(fisher(evaluate, x))
                        assert vals[0] > 0
                        evmin = vals[0]
                        pred = np.sqrt(np.mean(1 / vals) / size)
                        fms = 1000 * (perf_counter() - start)
                    a, m, _ = evaluate(x)
                    b, ref, _ = transfer(x)
                    ze, me = abs(a - b), max(abs(m - ref))
                    assert ze < 1e-10 and me < 1e-11
                    error = x - truth
                    risk = b - z - error @ expected
                    assert risk >= -1e-10
                    if not size:
                        assert max(abs(error)) < 2e-4
                    naive = np.arctanh(np.clip(obs, -np.tanh(3), np.tanh(3)))
                    out.writerow(
                        [
                            model,
                            trial,
                            size or "exact",
                            calls,
                            res,
                            ns,
                            wall,
                            sum(x * truth <= 0),
                            sum(obs * truth <= 0),
                            np.mean(error**2) ** 0.5,
                            max(abs(error)),
                            sum(abs(x) >= 3 - 1e-8),
                            risk,
                            b - z - error @ held,
                            kl(np.zeros(len(x))),
                            kl(naive),
                            ze,
                            me,
                            evmin,
                            pred,
                            fms,
                        ]
                    )
                    sys.stdout.flush()


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve())
