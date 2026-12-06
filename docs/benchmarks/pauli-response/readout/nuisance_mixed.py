"""Test the coset exclusions against dense tangents at finite nuisance angles."""

import csv
from pathlib import Path
import subprocess
import sys
import tempfile

import study
from study import np
from reference_design import search, augment
from reference_mixed import fixture


def check(n, seed):
    targets = 4
    prog = fixture(n, targets, seed)
    res = search(prog, targets, range(n))
    if res is None:
        return
    prog = augment(prog, res[-1])
    _, undo, ys, masks, c, _ = study.compile_plan(prog, targets)
    assert np.all(np.count_nonzero(c, axis=0) == 1)
    rng = np.random.default_rng(seed + 531 * n)
    rows = study.walsh(masks, n)
    suffix = [*undo, *(f"D {j}" for j in ys), *(f"H {j}" for j in range(n))]
    for m in (1, 3, 6):
        lines = prog.splitlines()
        for j in range(m):
            loc = rng.integers(2, len(lines) + 1)
            s = " ".join(
                rng.choice(list("XYZ")) + str(i)
                for i in rng.choice(n, rng.integers(1, n + 1), replace=False)
            )
            lines.insert(loc, f"R {targets + j} 1 {s}")
        f = study.tmp / "g"
        f.write_text("\n".join(lines))
        output = subprocess.check_output(
            [study.exe, f, str(targets + m), "nuisance", str(targets)], text=True
        ).splitlines()
        table = dict(tuple(map(int, row.split())) for row in output[1:])
        ids = np.array([table[x] for x in masks])
        colids = ids[np.argmax(abs(c), axis=0)]
        v = study.state(
            "\n".join(lines + suffix), np.r_[np.zeros(targets), rng.uniform(-2, 2, m)]
        )
        means = abs(v[0]) ** 2 @ rows
        jac = rows.T @ (2 * (v[0].conj() * v[1 : targets + 1]).real.T)
        a = means[ids != 0]
        b = jac[ids[:, None] != colids]
        ea = np.max(abs(a), initial=0.0)
        eb = np.max(abs(b), initial=0.0)
        assert max(ea, eb) < 1e-11
        out.writerow(
            [
                n,
                seed,
                m,
                output[0],
                len(a),
                len(b),
                ea,
                eb,
                int(np.count_nonzero(abs(means) > 1e-8)),
                int(np.count_nonzero((abs(jac) > 1e-8) & (c == 0))),
            ]
        )


if __name__ == "__main__":
    study.exe = Path(sys.argv[1]).resolve()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width seed faults rank forbidden_means forbidden_derivs max_mean_residual max_deriv_residual nonzero_means nonzero_cross".split()
    )
    with tempfile.TemporaryDirectory() as d:
        study.tmp = Path(d)
        for n in (4, 6, 9):
            for seed in range(35500, 35532):
                check(n, seed)
