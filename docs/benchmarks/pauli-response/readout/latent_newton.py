"""Compare bounded fits using structured and dense conditional curvature."""

import csv
from pathlib import Path
import sys
from time import perf_counter_ns

import numpy as np
from scipy.linalg import solve

from latent_inverse import engine, fit, instance, observe
from latent_ising import fixture, transfer


def residual(x, g):
    return np.max(abs(x - np.clip(x - g, -3, 3)))


def optimize(evaluate, obs, method):
    ns = 0
    calls = 0
    if method == "lbfgs":

        def fg(k):
            z, m, _, ns = evaluate(k, "means")
            return z, m, ns

        x, calls, _, native, wall = fit(fg, obs)
        return x, calls, 0, 0, native, wall
    start = perf_counter_ns()

    def model(x):
        nonlocal calls, ns
        if method == "dense":
            z, m, H, t = evaluate(x, "hessian")
            H = H.reshape(len(x), len(x)).copy()
            free = (abs(x) != 3) | ((obs - m) * x < 0)
            step = np.zeros(len(x))
            if free.all():
                step = solve(H, obs - m, assume_a="pos")
            elif free.any():
                step[free] = solve(
                    H[np.ix_(free, free)], (obs - m)[free], assume_a="pos"
                )
        else:
            z, m, step, t = evaluate(x, "step", obs)
        calls += 1
        ns += t
        return z - x @ obs, m - obs, step

    x = np.zeros(len(obs))
    f, g, d = model(x)
    back = fallback = 0
    for i in range(500):
        if residual(x, g) < 1e-12:
            break
        accepted = False
        for direction in [d, -g]:
            scale = 1.0 / max(1.0, np.max(abs(direction))) if method != "plain" else 1.0
            for _ in range(32):
                new = np.clip(x + scale * direction, -3, 3)
                slope = g @ (new - x)
                if slope < 0:
                    nf, ng, nd = model(new)
                    slack = 64 * np.finfo(float).eps * (1 + len(x) + abs(f))
                    if nf <= f + 1e-4 * slope or (
                        abs(slope) < slack
                        and nf <= f + slack
                        and residual(new, ng) < residual(x, g)
                    ):
                        x, f, g, d = new, nf, ng, nd
                        accepted = True
                        break
                scale *= 0.5
                back += 1
            if accepted:
                break
            fallback += 1
        assert accepted, (residual(x, g), i)
    assert residual(x, g) < 1e-12, (residual(x, g), back, fallback)
    return x, calls, back, fallback, ns / 1e6, (perf_counter_ns() - start) / 1e6


def run(exe, repeats):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "model trial snapshots repeat method calls backtracks fallbacks native_ms wall_ms residual bounds wrong_signs rmse max_error kl held_out objective_gap dense_distance".split()
    )
    n = 80
    edges, *_ = fixture(n, "positive")
    with engine(exe, n) as evaluate:
        for model in ["random", "frustrated"]:
            for trial in range(5):
                truth, train, test = instance(n, edges, model, trial)
                data = observe(truth, edges, 32768, train)
                held = observe(truth, edges, 8192, test).mean(axis=1)
                z, expected, _ = transfer(truth)
                for size in [64, 256, 1024, 4096, 32768, 0]:
                    obs = data[:, :size].mean(axis=1) if size else expected
                    for repeat in range(repeats):
                        methods = ["implicit", "dense", "lbfgs", "plain"]
                        j = (trial + repeat) % len(methods)
                        fits = {
                            m: optimize(evaluate, obs, m)
                            for m in methods[j:] + methods[:j]
                        }
                        xd = fits["dense"][0]
                        zd = transfer(xd)[0]
                        for m, (x, *stats) in fits.items():
                            y, means, _ = transfer(x)
                            r = residual(x, means - obs)
                            assert np.all(abs(x) <= 3)
                            gap = y - zd - (x - xd) @ obs
                            delta = x - truth
                            dist = np.max(abs(x - xd))
                            if m != "lbfgs":
                                assert r < 2e-10 and dist < 1e-6
                                if not size:
                                    assert np.max(abs(delta)) < 1e-7
                            else:
                                assert r < 3e-6 and abs(gap) < 1e-7
                            out.writerow(
                                [
                                    model,
                                    trial,
                                    size or "exact",
                                    repeat,
                                    m,
                                    *stats,
                                    r,
                                    sum(abs(x) == 3),
                                    sum(truth * x <= 0),
                                    np.mean(delta**2) ** 0.5,
                                    max(abs(delta)),
                                    y - z - delta @ expected,
                                    y - z - delta @ held,
                                    gap,
                                    dist,
                                ]
                            )
                        sys.stdout.flush()


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), int(sys.argv[2]))
