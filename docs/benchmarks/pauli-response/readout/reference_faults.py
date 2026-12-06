"""Compare nuisance cosets with full state-vector signals and sensitivities."""

import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from reference_shots import N, circuit, np, score, state


def layout(plan, mode):
    lines = plan["gates"]
    start = next(i for i, s in enumerate(lines) if s.startswith("R "))
    stop = 1 + max(i for i, s in enumerate(lines) if s.startswith("R "))
    faults = []
    if mode == "local":
        for i in [*range(start - 4, start), *range(stop, stop + 4)]:
            name, w = lines[i].split()
            assert name == "H"
            for axis in "XYZ":
                faults.append((i + 1, axis + w))
    if mode == "correlated":
        faults.append((start, "X0 Z1"))
    return faults


def insert(plan, faults):
    g = plan["gates"].copy()
    for j, (i, s) in reversed(list(enumerate(faults))):
        g.insert(i, f"R {16 + j} 1 {s}")
    return g


def program(plan, faults):
    g = insert(plan, faults)
    end = next(i for i, s in enumerate(g) if s.startswith("D "))
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "g"
        f.write_text("\n".join(["18", "Z0", *g[:end]]))
        output = subprocess.check_output(
            [exe, f, str(16 + len(faults)), "nuisance", "16"], text=True
        ).splitlines()
    table = dict(tuple(map(int, row.split())) for row in output[1:])
    ids = np.array([table[x] for x in plan["masks"]])
    coeff = np.array(plan["coeff"])
    assert np.array_equal(abs(coeff).sum(0), np.ones(16)) and np.array_equal(
        abs(coeff).sum(1), np.ones(16)
    )
    ids = ids[np.argmax(abs(coeff), axis=0)]
    return circuit(dict(gates=g)), int(output[0]), ids


def maximum(x):
    return np.max(abs(x), initial=0.0)


def sensitivity(plan, rows):
    local = layout(plan, "local")
    cases = [("ideal", [], np.zeros(0))]
    for i, f in enumerate(local):
        cases.append((f"{f[0]}-{f[1]}", [f], np.array([0.1])))
    rng = np.random.default_rng(35490)
    directions = rng.standard_normal((8, 3))
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    for a in (0.01, 0.1, 0.3, 1.0):
        cases.append((f"all-{a}", local, a * directions.ravel()))
    cases.append(("correlated", layout(plan, "correlated"), np.array([0.1])))
    out.writerow(
        "case rank classes zero_max forbidden_bias forbidden_derivative cross_max max_gain_change min_singular".split()
    )
    for name, faults, angles in cases:
        seq, rank, ids = program(plan, faults)
        v = state(seq, np.r_[np.zeros(16), angles])
        mean = (abs(v) ** 2) @ rows
        jac = np.empty((16, 16))
        for j, a in enumerate(np.pi * np.eye(16)):
            # All faults outside the pulses. One active slot composes
            # to a single Pauli rotation between the faulty unitaries.
            d = state(seq, np.r_[a, angles])
            jac[:, j] = (v.conj() * d).real @ rows
        fb = maximum(mean[ids != 0])
        fj = maximum(jac[ids[:, None] != ids])
        assert max(fb, fj) < 2e-11
        if name == "correlated":
            assert ids[0] == 0 and abs(mean[0] - np.sin(0.1)) < 2e-11
        else:
            assert 0 not in ids
        out.writerow(
            [
                name,
                rank,
                " ".join(map(str, ids)),
                maximum(mean),
                fb,
                fj,
                maximum(jac - np.diag(np.diag(jac))),
                maximum(np.diag(jac) - 1),
                np.linalg.svd(jac, compute_uv=False)[-1],
            ]
        )


def finite(plan, rows):
    seq, _, _ = program(plan, layout(plan, "local"))
    rng = np.random.default_rng(35491)
    out.writerow(
        "vector scale max_increment rms_increment rms_total wrong_signs".split()
    )
    for i in range(64):
        theta = rng.choice([-1, 1], 16) * rng.uniform(0.03, 0.09, 16)
        directions = rng.standard_normal((8, 3))
        directions /= np.linalg.norm(directions, axis=1, keepdims=True)
        for a in (0, 0.01, 0.1, 0.3, 1.0):
            v = state(seq, np.r_[theta, a * directions.ravel()])
            mean = (abs(v) ** 2) @ rows
            if a == 0:
                baseline = mean
            dx = mean - baseline
            out.writerow(
                [
                    i,
                    a,
                    maximum(dx),
                    np.sqrt(np.mean(dx**2)),
                    np.sqrt(np.mean((mean - theta) ** 2)),
                    (mean * theta <= 0).sum(),
                ]
            )


if __name__ == "__main__":
    exe = Path(sys.argv[1]).resolve()
    plan = json.load(open(sys.argv[2]))["plans"][-1]
    rows = score(plan, np.arange(2**N, dtype=np.uint32))
    out = csv.writer(sys.stdout, lineterminator="\n")
    {"sensitivity": sensitivity, "finite": finite}[sys.argv[3]](plan, rows)
