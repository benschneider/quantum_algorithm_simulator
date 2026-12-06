"""Independent check by sampling physical bit strings with readout flips."""

import csv
import json
from pathlib import Path
import sys

from budget import RATE, ETA, directions, setup, state, np, inverses, risk
from budget_moments import moments, operators, tables
from reference_faults import insert, layout


def physical(seq, rows, p, rng, shots, reps):
    pr = abs(state(seq, p)) ** 2
    # Full physical readout error distribution.
    idx = np.arange(len(pr))
    for i in range(18):
        pr = (1 - RATE) * pr + RATE * pr[idx ^ (1 << i)]
    cdf = np.cumsum(pr)
    return np.stack(
        [
            rows[np.searchsorted(cdf, rng.random(shots) * cdf[-1])].mean(0)
            for _ in range(reps)
        ]
    )


def check(exe, plan):
    rng = np.random.default_rng(35925)
    groups, seq, rows = setup(exe, plan)
    shifts = np.zeros((4, 16))
    at = np.zeros(16, int)
    for i, group in enumerate(groups):
        for j, _, _ in group:
            shifts[i, j] = np.pi / 2
            at[j] = i
    points = []
    n = 8
    reps = 64
    k = 1024
    shots = 15360
    for _ in range(n):
        phi = 0.1 * directions(rng)
        theta = rng.choice([-1, 1], 16) * rng.uniform(0.03, 0.09, 16)
        points.extend(np.r_[s, phi] for s in [*shifts, theta])
    m = moments(
        exe, insert(plan, layout(plan, "local")), operators(plan)[0], np.array(points)
    )
    data = tables(m, plan, RATE)
    out.writerow("profile predicted_mse observed_mse sample_se".split())
    zs = []
    for i in range(n):
        cal = data[5 * i : 5 * i + 4]
        target = data[5 * i + 4]
        inv, _ = inverses(rng, cal, at, k)
        t = points[5 * i + 4][:16].reshape(2, 8).T
        b, v = risk(inv, t[None], target[None, None])[0]
        model = b + v / shots
        meas = []
        for j, p in enumerate(points[5 * i : 5 * i + 5]):
            meas.append(physical(seq, rows, p, rng, k if j < 4 else shots, reps))
        A = np.empty((reps, 8, 2, 2))
        for j, g in enumerate(at):
            idx = j % 8
            A[:, idx, :, j // 8] = meas[g][:, [idx, idx + 8]]
        A[np.linalg.det(A) < 0.25] = ETA * np.eye(2)
        y = meas[-1].reshape(reps, 2, 8).swapaxes(-1, -2)
        pred = np.linalg.solve(A, y[..., None])[..., 0]
        obs = ((pred - t) ** 2).mean((1, 2))
        se = obs.std(ddof=1) / np.sqrt(reps)
        zs.append((obs.mean() - model) / se)
        out.writerow([i, model, obs.mean(), se])
    assert max(abs(np.array(zs))) < 5


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    check(Path(sys.argv[1]).resolve(), json.load(open(sys.argv[2]))["plans"][-1])
