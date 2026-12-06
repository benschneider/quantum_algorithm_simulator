"""Verify grouped finite probes, oddness and shift certificates on mixed circuits."""

import csv
from pathlib import Path
import sys
import tempfile

from calibration import batches
import study
from study import np
from reference_design import search, augment
from reference_mixed import fixture


def check(n, seed):
    t = 4
    tied = seed % 2
    prog = fixture(n, t + tied, seed)
    if tied:
        prog = prog.replace("R 4 ", "R 0 ")
    res = search(prog, t, range(n))
    if res is None:
        return
    prog = augment(prog, res[-1])
    _, undo, ys, masks, _, _ = study.compile_plan(prog, t)
    rng = np.random.default_rng(seed + 531 * n)
    rows = study.walsh(masks, n)
    suffix = [*undo, *(f"D {j}" for j in ys), *(f"H {j}" for j in range(n))]
    m = seed % 3
    lines = prog.splitlines()
    for j in range(m):
        loc = rng.integers(2, len(lines) + 1)
        s = " ".join(
            rng.choice(list("XYZ")) + str(i)
            for i in rng.choice(n, rng.integers(1, n + 1), replace=False)
        )
        lines.insert(loc, f"R {t + j} 1 {s}")
    groups = batches(study.exe, "\n".join(lines), t, t + m)
    phi = rng.uniform(-2, 2, m)
    post = "\n".join(lines + suffix)
    v = study.state(post, np.r_[np.zeros(t), phi])
    jac = rows.T @ (2 * (v[0].conj() * v[1 : t + 1]).real.T)

    def means(p):
        return abs(study.state(post, np.r_[p, phi])[0]) ** 2 @ rows

    ef = eo = ed = 0.0
    singles = odds = 0
    for group in groups:
        angles = np.zeros(t)
        for j, w, _, _ in group:
            angles[j] = np.pi / (2 * w) if w > 0 else rng.uniform(-2, 2)
        plus, minus = means(angles), means(-angles)
        for j, w, odd, r in group:
            ref = means(np.eye(t)[j] * angles[j])
            ef = max(ef, np.max(abs(plus[r] - ref[r])))
            if odd:
                odds += 1
                eo = max(eo, np.max(abs(plus[r] + minus[r])))
            if w >= 0:
                singles += 1
                d = np.zeros(len(masks))
                d[r] = w * (plus[r] if odd else (plus[r] - minus[r]) / 2)
                ed = max(ed, np.max(abs(d - jac[:, j])))
    assert max(ef, eo, ed) < 1e-11
    out.writerow([n, seed, tied, m, len(groups), singles, odds, ef, eo, ed])


if __name__ == "__main__":
    study.exe = Path(sys.argv[1]).resolve()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width seed tied faults groups single_frequency odd max_finite_error max_odd_error max_derivative_error".split()
    )
    with tempfile.TemporaryDirectory() as d:
        study.tmp = Path(d)
        for n in (4, 6, 9):
            for seed in range(35800, 35832):
                check(n, seed)
