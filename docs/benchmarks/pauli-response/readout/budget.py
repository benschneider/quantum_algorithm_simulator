"""Equal-total-shot comparison with separate allocation and evaluation devices."""

import csv
import json
from pathlib import Path
import sys

from calibration_ladder import directions, setup
from reference_faults import insert, layout
from reference_shots import state
from budget_moments import moments, operators, probs, tables, np

RATE = 0.01
ETA = (1 - 2 * RATE) ** 2
LEVELS = (0, 64, 256, 1024, 4096)
SCENARIOS = ("stable", "drift", "replaced")
PAIRS = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]])
DRAWS = 256
DEVICES = 128
VECTORS = 8


def generate(exe, plan):
    groups, seq, rows = setup(exe, plan)
    shifts = np.zeros((4, 16))
    at = np.zeros(16, int)
    for i, group in enumerate(groups):
        for j, w, r in group:
            assert w == 1 and set(r) == {j % 8, j % 8 + 8}
            shifts[i, j] = np.pi / 2
            at[j] = i
    assert np.all(at[:8] != at[8:])
    rng = np.random.default_rng(35921)
    angles = rng.choice([-1, 1], (DEVICES, VECTORS, 16)) * rng.uniform(
        0.03, 0.09, (DEVICES, VECTORS, 16)
    )
    points = []
    for theta in angles:
        phi = 0.1 * directions(rng)
        for s in shifts:
            points.append(np.r_[s, phi])
        for f in (phi, phi + 0.05 * directions(rng), 0.1 * directions(rng)):
            for t in theta:
                points.append(np.r_[t, f])
    masks, sign = operators(plan)
    assert np.all(np.bitwise_count(masks[:16]) == 2)
    x = moments(exe, insert(plan, layout(plan, "local")), masks, np.array(points))
    # Full Qulacs probabilities, all first and product moments, first
    # profile and 20 randomly chosen other points.
    err = 0.0
    obs = np.column_stack((rows, rows[:, :8] * rows[:, 8:]))
    for i in [
        *range(4 + 3 * VECTORS),
        *rng.choice(np.arange(4 + 3 * VECTORS, len(x)), 20, replace=False),
    ]:
        ref = abs(state(seq, points[i])) ** 2 @ obs
        err = max(err, np.max(abs(x[i] * sign - ref)))
    assert err < 1e-11
    print("qulacs max moment error", err, file=sys.stderr)
    data = tables(x, plan, RATE).reshape(DEVICES, 4 + 3 * VECTORS, 8, 3)
    return angles.reshape(DEVICES, VECTORS, 2, 8).swapaxes(-1, -2), at, data


def inverses(rng, cal, at, k):
    # Shape (draws,edges,input slot,output row), then transpose.
    if not k:
        return np.broadcast_to(np.eye(2) / ETA, (1, 8, 2, 2)), 0
    p = probs(cal[at.reshape(2, 8).T, np.arange(8)[:, None]])
    counts = rng.multinomial(k, p, size=(DRAWS, 8, 2))
    m = (counts @ PAIRS / k).swapaxes(-1, -2)
    unstable = np.linalg.det(m) < 0.25
    m[unstable] = ETA * np.eye(2)
    return np.linalg.inv(m), int(unstable.sum())


def risk(inv, theta, test):
    # Conditional MSE of A times the sampled mean is squared bias
    # plus trace(A cov A^T)/N for each block. Integrate the random A
    # via its first and second moments over calibration draws.
    avg = inv.mean(axis=0)
    gram = (inv.swapaxes(-1, -2) @ inv).mean(axis=0)
    mu = test[..., :2]
    pred = np.einsum("eij,svej->svei", avg, mu)
    square = np.einsum("svei,eij,svej->sve", mu, gram, mu)
    b = square - 2 * (theta * pred).sum(-1) + (theta * theta).sum(-1)
    v = gram.trace(axis1=-2, axis2=-1) + 2 * gram[:, 0, 1] * test[..., 2] - square
    assert min(b.min(), v.min()) > -1e-12
    return np.stack([b.mean((1, 2)), v.mean((1, 2))], axis=-1) / 2


def coefficients(theta, at, data):
    rng = np.random.default_rng(35922)
    out.writerow("device scenario per_setting bias_sq variance fallback".split())
    for i, (t, device) in enumerate(zip(theta, data)):
        cal = device[:4]
        test = device[4:].reshape(3, VECTORS, 8, 3)
        for k in LEVELS:
            inv, n = inverses(rng, cal, at, k)
            vals = risk(inv, t, test)
            for s, (b, v) in zip(SCENARIOS, vals):
                out.writerow([i, s, k, b, v, n])


def summary(path):
    coef = np.full((DEVICES, 3, len(LEVELS), 2), np.nan)
    with open(path) as f:
        for r in csv.DictReader(f):
            coef[
                int(r["device"]),
                SCENARIOS.index(r["scenario"]),
                LEVELS.index(int(r["per_setting"])),
            ] = [float(r["bias_sq"]), float(r["variance"])]
    assert np.isfinite(coef).all()
    train, test = np.split(coef, 2)
    boot = np.random.default_rng(35923).integers(len(test), size=(2000, len(test)))
    out.writerow(
        "budget reuse scenario per_setting measurement_shots baseline_rms policy_rms ratio_low ratio_high".split()
    )
    for budget in (4096, 16384, 65536):
        for reuse in (1, 2, 4, 8, 16, 32, 64, 128):
            ns = budget - 4 * np.array(LEVELS) // reuse
            assert np.all((budget - ns) * reuse == 4 * np.array(LEVELS))
            weights = np.stack([np.ones(len(ns)), 1 / np.maximum(1, ns)], axis=-1)
            # Choose the policy on stable training profiles only.
            costs = (train[:, 0].mean(0) * weights).sum(-1)
            costs[ns <= 0] = np.inf
            j = costs.argmin()
            for name, scene in zip(SCENARIOS, test.swapaxes(0, 1)):
                r = (scene[:, [0, j]] * weights[[0, j]]).sum(-1)
                interval = np.sqrt(r[boot].mean(1))
                lo, hi = np.quantile(interval[:, 1] / interval[:, 0], [0.025, 0.975])
                out.writerow(
                    [budget, reuse, name, LEVELS[j], ns[j], *np.sqrt(r.mean(0)), lo, hi]
                )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    if sys.argv[1] == "summary":
        summary(sys.argv[2])
    else:
        coefficients(
            *generate(
                Path(sys.argv[1]).resolve(), json.load(open(sys.argv[2]))["plans"][-1]
            )
        )
