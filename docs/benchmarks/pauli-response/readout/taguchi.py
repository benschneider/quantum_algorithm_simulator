"""Taguchi screen and independent full-grid confirmation for two workflows."""

import csv
import itertools
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import solve

from latent_contrast import distributions, errors, noisy, walsh
from latent_inverse import engine, instance, observe
from latent_ising import fixture, transfer
from latent_newton import optimize, residual

ROOT = Path(__file__).parent / "latent/taguchi"
PROBES = [0.15, 0.30, 0.45]
BUDGET = [8192, 32768, 131072]
ORDER = ["++--", "+-+-", "+--+"]
NAMES = {"fit": ["compact", "bounds", "cap"], "angles": ["probe", "budget", "order"]}
FIELDS = "id workflow phase seed replicate a b c outer1 outer2".split()


def GRID(k):
    return list(itertools.product(range(k), repeat=3))


def write(name, rows):
    ROOT.mkdir(exist_ok=True)
    with (ROOT / name).open("w") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read(name):
    with (ROOT / name).open() as f:
        return list(csv.DictReader(f))


def design():
    rng = np.random.default_rng(37631)
    rows = []
    for flow, k in [("fit", 2), ("angles", 3)]:
        screen = [(a, b, (a + b) % k) for a in range(k) for b in range(k)]
        for i, j in itertools.combinations(range(3), 2):
            assert len(set((v[i], v[j]) for v in screen)) == k * k
        for phase, seeds in [("screen", range(101, 105)), ("confirm", range(301, 305))]:
            for seed in seeds:
                for rep in range(2 if flow == "fit" else 1):
                    block = list(
                        itertools.product(
                            screen if phase == "screen" else GRID(k), range(2), range(2)
                        )
                    )
                    rng.shuffle(block)
                    for (a, b, c), u, v in block:
                        rows.append(
                            dict(
                                zip(
                                    FIELDS,
                                    [len(rows), flow, phase, seed, rep, a, b, c, u, v],
                                )
                            )
                        )
    for row in rows:
        a, b, c, u, v = [row[k] for k in ("a", "b", "c", "outer1", "outer2")]
        if row["workflow"] == "fit":
            controls = [
                ("dense", "compact")[a],
                ("projected", "bound-aware")[b],
                ("uncapped", "capped")[c],
            ]
            noise = [("random", "frustrated")[u], (64, 32768)[v]]
        else:
            controls = [PROBES[a], BUDGET[b], ("AABB", "ABAB", "ABBA")[c]]
            noise = [(0.04, 0.12)[u], 0.06 * v]
        row.update(
            zip(
                ["control_a", "control_b", "control_c", "condition_1", "condition_2"],
                controls + noise,
            )
        )
    write("matrix.csv", rows)


def dense_step(H, x, r, bounds):
    active = np.where((abs(x) == 3) & (x * r >= 0), np.sign(x), 0)
    initial = active.copy()

    def reduced(active):
        free = active == 0
        d = np.where(free, 0, 3 * active - x)
        if free.all():
            d = solve(H, r, assume_a="pos")
        elif free.any():
            d[free] = solve(H[np.ix_(free, free)], (r - H @ d)[free], assume_a="pos")
        return d

    seen = set()
    for _ in range(32):
        if active.tobytes() in seen:
            break
        seen.add(active.tobytes())
        d = reduced(active)
        free = active == 0
        if not bounds:
            return d
        add = free & (abs(x + d) > 3 + 1e-13)
        release = (~free) & ((H @ d - r) * active > 1e-13)
        if not np.any(add | release):
            return d
        active[add] = np.sign((x + d)[add])
        active[release] = 0
    active = initial
    d = np.zeros_like(x)
    for _ in range(8 * len(x)):
        target = reduced(active)
        y = x + target
        blocked = np.flatnonzero((active == 0) & (abs(y) > 3 + 1e-13))
        if len(blocked):
            t = np.clip(
                (3 * np.sign(y[blocked]) - x[blocked] - d[blocked])
                / (target[blocked] - d[blocked]),
                0,
                1,
            )
            j = blocked[np.argmin(t)]
            d += t.min() * (target - d)
            active[j] = np.sign(y[j])
            d[j] = 3 * active[j] - x[j]
        else:
            d = target
            violation = (H @ d - r) * active
            if max(violation) <= 1e-13:
                return d
            active[np.argmax(violation)] = 0
    raise RuntimeError("dense subproblem did not settle")


def fit_case(evaluate, obs, a, b, c):
    def direction(x, _, y):
        if a:
            z, m, d, t = evaluate(x, "box" if b else "step", y)
            return z, m, d[: len(x)], t
        z, m, h, t = evaluate(x, "hessian")
        return z, m, dense_step(h.reshape(len(x), len(x)), x, y - m, b), t

    return optimize(direction, obs, "implicit" if c else "plain")


def run_fit(exe, rows):
    edges, *_ = fixture(80, "positive")
    cases = {}
    answers = {}
    result = []
    with engine(exe, 80) as evaluate:
        for a, b, c in GRID(2):
            fit_case(evaluate, np.full(len(edges), 0.1), a, b, c)
        for row in rows:
            a, b, c, u, v, seed = [
                int(row[s]) for s in ["a", "b", "c", "outer1", "outer2", "seed"]
            ]
            if (seed, u) not in cases:
                truth, train, test = instance(
                    80, edges, ("random", "frustrated")[u], seed
                )
                data = observe(truth, edges, 32768, train)
                cases[seed, u] = (
                    data[:, :64].mean(1),
                    data.mean(1),
                    observe(truth, edges, 8192, test).mean(1),
                )
            case = cases[seed, u]
            obs = case[v]
            x, calls, back, _, native, wall = fit_case(evaluate, obs, a, b, c)
            z, m, _ = transfer(x)
            r = residual(x, m - obs)
            assert r < 2e-12 and np.max(abs(x)) <= 3
            loss = z - x @ case[2]
            ref, base = answers.setdefault((seed, u, v), (x, loss))
            delta = np.max(abs(ref - x))
            assert delta < 1e-8 and abs(loss - base) < 1e-8
            result.append(
                dict(
                    row,
                    wall_ms=wall,
                    native_ms=native,
                    calls=calls,
                    backtracks=back,
                    residual=r,
                    discrepancy=delta,
                    loss_diff=loss - base,
                )
            )
    return result


def run_angles(exe, rows):
    cases = {}
    result = []
    H = np.array([walsh(x) for x in np.eye(16)])
    for row in rows:
        a, b, c, u, v, seed = [
            int(row[s]) for s in ["a", "b", "c", "outer1", "outer2", "seed"]
        ]
        if seed not in cases:
            rng = np.random.default_rng([37632, seed])
            theta = rng.uniform(0.1, 0.45, 15) * rng.choice([-1, 1], 15)
            masks, ref, err = distributions(
                exe, 4, theta, [s for p in PROBES for s in (p, -p)]
            )
            cases[seed] = theta, masks, ref, err
        theta, masks, ref, err = cases[seed]
        rng = np.random.default_rng([37633, seed, a, b, c, u, v])
        samples = np.zeros((2, 64, 16))
        pop = np.zeros((2, 16))
        for j, sign in enumerate(ORDER[c]):
            i = int(sign == "-")
            pair = (0.04, 0.12)[u] + 0.06 * v * (j / 3 - 0.5)
            p = noisy(ref[2 * a + i], errors(4, pair - 0.08))
            samples[i] += rng.multinomial(BUDGET[b] // 4, p, 64)
            pop[i] += p / 2

        def invert(p, q):
            yp, ym = p @ H, q @ H
            valid = np.all(yp * ym > 0, axis=1)
            z = (np.log(abs(yp[valid])) - np.log(abs(ym[valid]))) @ H[:, masks] / 16
            x = np.arctan(np.tanh(z) / np.tan(PROBES[a]))
            return x, valid

        x, valid = invert(*samples)
        ctrl, _ = invert(pop[0:1], pop[1:])
        bias = np.max(abs(ctrl - theta))
        if c == 2 or not v:
            assert bias < 1e-11
        diff = x - theta
        fail = 64 - valid.sum()
        mse = (np.sum(diff**2) / 15 + fail * np.pi**2) / 64
        result.append(
            dict(
                row,
                rmse=np.sqrt(mse),
                valid_rmse=np.sqrt(np.mean(diff**2)) if len(x) else "",
                failures=fail,
                sign_errors=np.sum(x * theta <= 0),
                bias=bias,
                forward_error=err,
            )
        )
    return result


def execute(exe, phase):
    rows = read("matrix.csv")
    for flow, fn in [("angles", run_angles), ("fit", run_fit)]:
        result = fn(
            exe, [r for r in rows if r["phase"] == phase and r["workflow"] == flow]
        )
        write(f"{flow}_{phase}.csv", result)


if __name__ == "__main__":
    if sys.argv[1] == "design":
        design()
    else:
        execute(Path(sys.argv[2]).resolve(), sys.argv[1])
