"""Independent physical state-vector simulation of the compiled settings."""

import csv
import json
import sys
import numpy as np
from qulacs import QuantumState, gate

N = 18


def circuit(plan):
    result = []
    for line in plan["gates"]:
        name, i, *args = line.split()
        i = int(i)
        if name == "R":
            scale, *labels = args
            result.append(
                (
                    i,
                    float(scale),
                    [int(x[1:]) for x in labels],
                    ["IXYZ".index(x[0]) for x in labels],
                )
            )
        else:
            result.append(
                dict(H=gate.H, X=gate.X, C=gate.CNOT, D=gate.Sdag)[name](
                    i, *map(int, args)
                )
            )
    return result


def state(seq, angles):
    q = QuantumState(N)
    for g in seq:
        if isinstance(g, tuple):
            i, scale, w, p = g
            if not angles[i]:
                continue
            g = gate.PauliRotation(w, p, -angles[i] * scale)
        g.update_quantum_state(q)
    return q.get_vector()


def score(plan, ids):
    s = np.bitwise_count(
        ids[:, None] & np.array(plan["masks"], dtype=np.uint32)
    ).astype(np.int8)
    return (1 - 2 * (s % 2)) @ np.asarray(plan["coeff"])


def verify(plans):
    out.writerow(
        "setting gates cnot max_weight rank min_eigen max_eigen max_score_error".split()
    )
    for k, plan in enumerate(plans):
        seq = circuit(plan)
        v = state(seq, np.zeros(16))
        rows = score(plan, np.arange(2**N, dtype=np.uint32))
        err = 0
        # With a single slot active, its repeated pulses compose to
        # one rotation with unit scale. psi(pi) = 2 dpsi/dtheta at 0.
        for j, a in enumerate(np.pi * np.eye(16)):
            d = state(seq, a)
            err = max(err, np.max(abs(d / v - rows[:, j])))
        assert err < 1e-12 and np.max(abs(abs(v) ** 2 * 2**N - 1)) < 1e-12
        c = np.array(plan["coeff"])
        eigen = np.linalg.eigvalsh(c.T @ c)
        out.writerow(
            [
                k,
                len(seq),
                sum(s.startswith("C ") for s in plan["gates"]),
                max(x.bit_count() for x in plan["masks"]),
                np.linalg.matrix_rank(c),
                eigen[0],
                eigen[-1],
                err,
            ]
        )
    a, b, c = [np.array(p["coeff"]) for p in plans]
    assert np.array_equal((a.T @ a + b.T @ b) / 2, np.eye(16)) and np.array_equal(
        c.T @ c, np.eye(16)
    )


def shots(plans, trials):
    rng = np.random.default_rng(35123)
    theta = rng.uniform(0.03, 0.09, (trials, 16)) * rng.choice([-1, 1], (trials, 16))
    seq = [circuit(p) for p in plans]
    est = np.zeros((2, 3, trials, 16))
    for t, angles in enumerate(theta):
        for k, (p, g) in enumerate(zip(plans, seq)):
            prob = abs(state(g, angles)) ** 2
            count = 2048 if k == 1 else 4096
            ids = rng.choice(len(prob), count, p=prob).astype(np.uint32)
            for e in range(2):
                if e:
                    for w in range(N):
                        ids ^= (rng.random(count) < 0.01).astype(np.uint32) << w
                s = score(p, ids)
                if k == 0:
                    est[e, 0, t] = s.mean(0)
                    est[e, 1, t] = s[:2048].mean(0) / 2
                elif k == 1:
                    est[e, 1, t] += s.mean(0) / 2
                else:
                    est[e, 2, t] = s.mean(0)
    out.writerow("rate method trials shots all_top all_16 rmse_rad".split())
    for e in range(2):
        for k, name in enumerate(["original", "two-input", "rotated"]):
            ok = theta * est[e, k] > 0
            out.writerow(
                [
                    e * 0.01,
                    name,
                    trials,
                    4096,
                    ok[:, :8].all(1).sum(),
                    ok.all(1).sum(),
                    np.sqrt(((theta - est[e, k]) ** 2).mean()),
                ]
            )


if __name__ == "__main__":
    plans = json.load(open(sys.argv[1]))["plans"]
    out = csv.writer(sys.stdout, lineterminator="\n")
    if sys.argv[2] == "check":
        verify(plans)
    else:
        shots(plans, int(sys.argv[2]))
