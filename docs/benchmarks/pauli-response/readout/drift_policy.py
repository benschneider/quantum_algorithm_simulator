"""Compare refresh rules with fixed policies on two equal-budget periods."""

import csv
import json
from pathlib import Path
import sys

from budget import PAIRS, ETA, np
from drift_data import generate, CASES, PROFILES, R

DRAWS = 128
LEVELS = (64, 256, 512, 1024, 2048, 4096)
TAU = (0, 256, 512)


def draw(rng, prob, k):
    return (rng.multinomial(k, prob, size=(DRAWS, *prob.shape[:-1])) @ PAIRS).swapaxes(
        -2, -1
    )


def loss(m, theta, stats, n):
    # m ends in edge (8), output (2), input (2).
    a, b, c, d = m[..., 0, 0], m[..., 0, 1], m[..., 1, 0], m[..., 1, 1]
    det = a * d - b * c
    assert np.min(det) > 0.25
    a, b, c, d = d / det, -b / det, -c / det, a / det
    x, y, z = np.moveaxis(stats, -1, 0)
    xe = a[:, None, :] * x + b[:, None, :] * y
    ye = c[:, None, :] * x + d[:, None, :] * y
    bias = ((xe - theta[..., 0]) ** 2 + (ye - theta[..., 1]) ** 2).mean((1, 2))
    second = (a * a + b * b + c * c + d * d + 2 * (a * b + c * d) * z.mean(0)).mean(1)
    var = second - (xe**2 + ye**2).mean((1, 2))
    return (bias + var / n) / 2


def evaluate(data, budget, old):
    cal, theta, test, _ = data
    raw = np.broadcast_to(ETA * np.eye(2), (DRAWS, 8, 2, 2))
    scores = {}
    rng = np.random.default_rng(36102 + budget)
    for i in range(PROFILES):
        m0 = draw(rng, cal[i, 0], old) / old
        first = loss(m0, theta[i, 0], test[i, 0], budget - 4 * old // R)
        first_raw = loss(raw, theta[i, 0], test[i, 0], budget)
        for j in range(1, 4):

            def risk(m, k):
                assert (4 * k) % R == 0
                return loss(m, theta[i, j], test[i, j], budget - 4 * k // R)

            def save(key, v, k, changed=0.0):
                if key not in scores:
                    scores[key] = np.zeros((PROFILES, 3, 4))
                f = first_raw if key[0] == "never" else first
                scores[key][i, j - 1] = [
                    np.mean(f),
                    np.mean(v),
                    np.mean(k),
                    np.mean(changed),
                ]

            save(("never",), risk(raw, 0), 0)
            save(("reuse",), risk(m0, 0), 0)
            save(("abandon",), risk(raw, 0), 0)
            fresh = {}
            pooled = {}
            ref = {}
            c = 0.0
            prev = 0
            for k in LEVELS:
                c = c + draw(rng, cal[i, j], k - prev)
                prev = k
                fresh[k] = c / k
                for t in TAU:
                    ref[k, t] = risk((c + t * raw) / (k + t), k)
                    save(("fresh", k, t), ref[k, t], k, 1.0)
                    pooled[k, t] = risk((old * m0 + c + t * raw) / (old + k + t), k)
                    save(("pool", k, t), pooled[k, t], k)
                    for alpha in (0.125, 0.25, 0.5, 0.75):
                        est = alpha * m0 + (1 - alpha) * fresh[k]
                        save(
                            ("mix", k, t, alpha),
                            risk((k * est + t * raw) / (k + t), k),
                            k,
                        )
            # Raw cross responses are most sensitive to local gate
            # drift. Two diagnostics use the previous and pilot values.
            u = m0[:, :, [0, 1], [1, 0]]
            for p in (64, 256, 512, 1024):
                v = fresh[p][:, :, [0, 1], [1, 0]]
                var = 1 / p + 1 / old
                matched = ((u * (u - v)).sum((1, 2)) - 16 / old) / np.sqrt(
                    var * np.maximum((u * u).sum((1, 2)), 1e-12)
                )
                energy = ((u - v) ** 2).sum((1, 2)) / var
                peak = np.sort(((u - v) ** 2).sum(-1), axis=-1)[:, -2:].sum(-1) / var
                for kind, values, thresholds in (
                    ("peak", peak, (8, 12, 16, 20, 24)),
                    ("projection", matched, (0.5, 1.0, 1.5, 2.0, 2.5, 3.0)),
                    ("distance", energy, (16, 20, 24, 28, 32, 40)),
                ):
                    for h in thresholds:
                        changed = values > h
                        for k in LEVELS:
                            if k <= p:
                                continue
                            for t in TAU:
                                save(
                                    (kind, p, h, k, t),
                                    np.where(changed, ref[k, t], pooled[p, t]),
                                    np.where(changed, k, p),
                                    changed,
                                )
    return scores


def compare(scores, budget, old):
    # Train on 50% stable and 50% complete replacement. Partial
    # replacement is a stress test absent from training.
    def avg(a):
        return a[:, [0, 2], :2].mean()

    def best(kinds):
        return min(
            (k for k in scores if k[0] in kinds), key=lambda k: avg(scores[k][:64])
        )

    fixed = best({"never", "reuse", "fresh", "abandon", "pool", "mix"})
    policy = best({"projection", "distance", "peak"})
    policies = [
        ("never", ("never",)),
        ("reuse", ("reuse",)),
        ("fresh", best({"fresh"})),
        ("fixed", fixed),
        ("adaptive", policy),
        ("peak", best({"peak"})),
    ]
    boot = np.random.default_rng(36103).integers(64, size=(2000, 64))

    def metrics(a, j):
        if j == 3:
            return a[:, [0, 2]].mean(1)
        return a[:, j]

    for name, key in policies:
        for j, case in enumerate([*CASES, "mixture"]):
            x = metrics(scores[key][64:], j)
            b = metrics(scores[fixed][64:], j)
            ratios = np.sqrt(x[boot, :2].mean((1, 2)) / b[boot, :2].mean((1, 2)))
            lo, hi = np.quantile(ratios, [0.025, 0.975])
            out.writerow(
                [
                    budget,
                    0 if key[0] == "never" else old,
                    name,
                    " ".join(map(str, key)),
                    case,
                    np.sqrt(x[:, :2].mean()),
                    np.sqrt(x[:, 1].mean()),
                    4 * x[:, 2].mean(),
                    x[:, 3].mean(),
                    lo,
                    hi,
                ]
            )


if __name__ == "__main__":
    data = generate(
        Path(sys.argv[1]).resolve(), json.load(open(sys.argv[2]))["plans"][-1]
    )
    print("max joint error", data[-1], file=sys.stderr)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "budget first_per_setting method policy scenario rms second_rms mean_second_cal_shots refresh_fraction ratio_low ratio_high".split()
    )
    for budget, old in ((16384, 1024), (65536, 4096)):
        compare(evaluate(data, budget, old), budget, old)
