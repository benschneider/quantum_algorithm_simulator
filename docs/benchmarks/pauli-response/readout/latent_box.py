"""Check compact bound-aware Newton directions and benchmark the fits."""

import csv
from pathlib import Path
import sys

import numpy as np

from latent_covariance import reference
from latent_inverse import engine, instance, observe
from latent_ising import transfer, fixture
from latent_newton import optimize, residual


def check_direction(x, d, obs):
    _, mu, _ = transfer(x)
    g = mu - obs + reference(x) @ d
    r = residual(x + d, g)
    assert r < 1e-10 and np.max(abs(x + d)) < 3 + 1e-11, r
    return r


def stress(exe):
    rng = np.random.default_rng(37620)
    worst = 0.0
    cycles = 0
    with engine(exe, 8) as evaluate:
        for _ in range(256):
            x = rng.uniform(-3, 3, 22)
            obs = rng.uniform(-1, 1, 22)
            _, _, s, _ = evaluate(x, "box", obs)
            cycles += s[-1]
            worst = max(worst, check_direction(x, s[:-2], obs))
    print(
        f"256 stress directions, {cycles:.0f} fallbacks, max residual {worst:.3g}",
        file=sys.stderr,
    )


def fit(evaluate, obs, method, check):
    inner = cycles = 0
    trajectory = []

    def step(x, mode, y):
        nonlocal inner, cycles
        assert mode == "step"
        z, m, v, ns = evaluate(x, "box", y)
        inner += int(v[-2])
        cycles += int(v[-1])
        if check:
            trajectory.append((x, v[:-2]))
        return z, m, v[:-2], ns

    if method == "box":
        x, *stats = optimize(step, obs, "plain")
    else:
        x, *stats = optimize(evaluate, obs, method)
        inner = stats[0]
    worst = max((check_direction(k, d, obs) for k, d in trajectory), default=0.0)
    return x, *stats, inner, cycles, len(trajectory), worst


def run(exe, repeats):
    stress(exe)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "model trial snapshots repeat method calls backtracks fallbacks native_ms wall_ms inner cycle_fallbacks checks worst_step residual wrong_signs bounds max_error kl held_out plain_distance plain_loss_gap".split()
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
                    for repeat in range(-1, repeats):
                        methods = ["box", "implicit", "plain"]
                        j = (trial + repeat) % 3
                        fits = {
                            m: fit(evaluate, obs, m, repeat == -1)
                            for m in methods[j:] + methods[:j]
                        }
                        xp = fits["plain"][0]
                        zp = transfer(xp)[0]
                        for m, (x, *stats) in fits.items():
                            y, mu, _ = transfer(x)
                            r = residual(x, mu - obs)
                            err = x - truth
                            dist = np.max(abs(x - xp))
                            gap = y - zp - (x - xp) @ held
                            assert r < 2e-12 and dist < 1e-8 and abs(gap) < 1e-8
                            assert np.max(abs(x)) <= 3
                            assert np.array_equal(np.sign(x), np.sign(xp))
                            assert np.array_equal(
                                abs(x) >= 3 - 1e-9, abs(xp) >= 3 - 1e-9
                            )
                            if not size:
                                assert max(abs(err)) < 1e-8
                            out.writerow(
                                [
                                    model,
                                    trial,
                                    size or "exact",
                                    repeat,
                                    m,
                                    *stats,
                                    r,
                                    sum(x * truth <= 0),
                                    sum(abs(x) >= 3 - 1e-9),
                                    max(abs(err)),
                                    y - z - err @ expected,
                                    y - z - err @ held,
                                    dist,
                                    gap,
                                ]
                            )
                        sys.stdout.flush()


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), int(sys.argv[2]))
