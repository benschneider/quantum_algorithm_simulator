"""Physical finite-shift calibration checks and drift experiments."""

import csv
import json
from pathlib import Path
import sys

from calibration import batches
from reference_faults import insert, layout
from reference_shots import circuit, np, score, state


def setup(exe, plan):
    g = insert(plan, layout(plan, "local"))
    end = next(i for i, s in enumerate(g) if s.startswith("D "))
    groups = batches(exe, "\n".join(["18", "Z0", *g[:end]]), 16, 40)
    assert all(odd for group in groups for _, _, odd, _ in group)
    slot = np.argmax(abs(np.array(plan["coeff"])), axis=1)
    groups = [[(j, w, slot[r]) for j, w, _, r in group] for group in groups]
    assert all(w == 1 for group in groups for j, w, r in group)
    seq = circuit(dict(gates=g))
    rows = score(plan, np.arange(1 << 18, dtype=np.uint32))
    return groups, seq, rows


def directions(rng):
    d = rng.standard_normal((8, 3))
    return (d / np.linalg.norm(d, axis=1, keepdims=True)).ravel()


def jac(groups, seq, rows, phi, center, single=False):
    result = np.zeros((16, 16))
    for group in groups:
        shift = np.zeros(16)
        for j, w, _ in group:
            shift[j] = np.pi / (2 * w)
        plus = abs(state(seq, np.r_[center + shift, phi])) ** 2
        if single:
            diff = plus @ rows
        else:
            minus = abs(state(seq, np.r_[center - shift, phi])) ** 2
            diff = (plus - minus) @ rows / 2
        for j, w, r in group:
            result[r, j] = w * diff[r]
    return result


def check(groups, seq, rows):
    rng = np.random.default_rng(35701)
    out.writerow("scale batches isolated grouped max_error positive_only_error".split())
    print([[j for j, _, _ in g] for g in groups], file=sys.stderr)
    for a in (0, 0.01, 0.1, 0.3, 1.0):
        phi = a * directions(rng)
        v = state(seq, np.r_[np.zeros(16), phi])
        full = np.column_stack(
            [
                (v.conj() * state(seq, np.r_[p, phi])).real @ rows
                for p in np.pi * np.eye(16)
            ]
        )
        got = jac(groups, seq, rows, phi, np.zeros(16))
        err = np.max(abs(got - full))
        one = np.max(abs(jac(groups, seq, rows, phi, np.zeros(16), True) - full))
        assert max(err, one) < 1e-11
        out.writerow([a, len(groups), 32, 2 * len(groups), err, one])


def drift(groups, seq, rows):
    rng = np.random.default_rng(35702)
    out.writerow("vector drift method rmse max_error wrong_signs min_singular".split())
    for i in range(48):
        phi = 0.1 * directions(rng)
        direction = directions(rng)
        theta = rng.choice([-1, 1], 16) * rng.uniform(0.03, 0.09, 16)
        matrices = [
            np.eye(16),
            jac(groups, seq, rows, phi, np.zeros(16), True),
            jac(groups, seq, rows, phi, theta),
        ]
        for drift in (0, 0.01, 0.05, 0.1, 0.2):
            y = abs(state(seq, np.r_[theta, phi + drift * direction])) ** 2 @ rows
            for method, m in zip(("raw", "zero", "in-place"), matrices):
                t = np.linalg.solve(m, y)
                out.writerow(
                    [
                        i,
                        drift,
                        method,
                        np.sqrt(np.mean((t - theta) ** 2)),
                        np.max(abs(t - theta)),
                        int((theta * t <= 0).sum()),
                        np.linalg.svd(m, compute_uv=False)[-1],
                    ]
                )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    args = setup(Path(sys.argv[1]).resolve(), json.load(open(sys.argv[2]))["plans"][-1])
    {"check": check, "drift": drift}[sys.argv[3]](*args)
