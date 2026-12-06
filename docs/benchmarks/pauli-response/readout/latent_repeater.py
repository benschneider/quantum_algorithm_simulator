"""Purify two pairs per link and swap the surviving links along a chain."""

import csv
from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile
import os
import numpy as np
from joint import physical


def circuit(m, memory=False):
    g = []
    rows = []
    for i in range(m):
        a = 4 * i
        for j in range(2):
            w = a + 2 * j
            g.extend([f"H {w}", f"C {w} {w + 1}", f"R {2 * i + j} 1 X{w + 1}"])
        if memory:
            g.append(f"R {2 * m + i} 1 X{a + 1}")
        g.extend([f"C {a} {a + 2}", f"C {a + 1} {a + 3}"])
        if memory:
            g.append(f"R {3 * m + i} 1 X{a + 1}")
        rows.append([a + 2, a + 3])
    # Each swap measures XX and ZZ on the two inner halves.
    x, z = [0], [4 * m - 3]
    for i in range(m - 1):
        a, b = 4 * i + 1, 4 * i + 4
        g.extend([f"C {a} {b}", f"H {a}"])
        x.append(a)
        z.append(b)
    # Endpoint Bell readout, with Pauli frame corrections by XOR.
    g.extend([f"C 0 {4 * m - 3}", "H 0"])
    return g, rows + [x, z]


def events(exe, m, g, rows, points):
    with tempfile.TemporaryDirectory() as d:
        path, r, p = [Path(d) / s for s in ("g", "r", "p")]
        path.write_text("\n".join([str(m * 4), "Z0", *g]))
        r.write_text("".join(" ".join(map(str, row)) + "\n" for row in rows))
        np.savetxt(p, points)
        with tempfile.TemporaryFile(mode="w+t") as out:
            with subprocess.Popen(
                [exe, path, str(len(points[0])), "events", r, p], stdout=out
            ) as proc:
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                assert not proc.returncode
            rss = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
            out.seek(0)
            build = int(out.readline())
            return np.loadtxt(out, ndmin=2), build, rss


def predict(m, params, memory):
    p = np.sin(params[: 2 * m].reshape(m, 2) / 2) ** 2
    if memory:
        p[:, 0] = np.where(params[2 * m : 3 * m] > 0, 1 - p[:, 0], p[:, 0])
    good = (1 - p).prod(axis=1)
    bad = p.prod(axis=1)
    if memory:
        flip = params[3 * m :] > 0
        good, bad = np.where(flip, bad, good), np.where(flip, good, bad)
    # Independent binary error labels, conditioned on both inputs
    # agreeing on each link. Swaps XOR all the surviving error labels.
    norm = good + bad
    return np.log(norm).sum(), (1 + np.prod((good - bad) / norm)) / 2


def verify(m, g, rows, v, points, memory):
    err = dense = 0.0
    for q, (p, (ly, ln, *_)) in enumerate(zip(points, v)):
        y, f = predict(m, p, memory)
        err = max(err, abs(y - ly), abs(f - np.exp(ln - ly)))
        if m <= 4 and (q < 4 or memory):
            ref = physical(4 * m, g, rows, p)
            dense = max(
                dense, abs(ref[:: 1 << m].sum() - np.exp(ly)), abs(ref[0] - np.exp(ln))
            )
    assert max(err, dense) < 1e-10
    return err, dense


def schedules(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "model persistence memory schedule delivery fidelity correct_mass pairs_per_delivery analytic_error dense_error".split()
    )
    g, rows = circuit(2, True)
    patterns = np.array(list(product([0, 1], repeat=8)))
    history = patterns[:, :4]
    errors = patterns[:, 4:]
    for model, angles in [
        ("sign", [0.8, -0.8]),
        ("magnitude", 2 * np.arcsin(np.sqrt([0.02, 0.25]))),
    ]:
        points = np.hstack([np.array(angles)[history], np.pi * errors])
        v, _, _ = events(exe, 2, g, rows, points)
        err, full = verify(2, g, rows, v, points, True)
        for corr in (-0.8, 0.0, 0.5, 0.8, 0.95, 1.0):
            for rate in (0.0, 0.005, 0.02):
                correct = []
                for name, slots in [
                    ("LLRR", [0, 1, 2, 3]),
                    ("LRLR", [0, 2, 1, 3]),
                    ("LRRL", [0, 3, 1, 2]),
                ]:
                    in_time = history[:, np.argsort(slots)]
                    same = in_time[:, 1:] == in_time[:, :-1]
                    weights = 0.5 * np.prod(
                        (1 + corr * (2 * same.astype(int) - 1)) / 2, axis=1
                    )
                    a, b, c, d = slots
                    waits = np.array([b - a, d - c, 3 - b, 3 - d])
                    probs = (1 - (1 - 2 * rate) ** waits) / 2
                    weights *= np.prod(np.where(errors, probs, 1 - probs), axis=1)
                    assert abs(weights.sum() - 1) < 1e-12
                    y, f = weights @ np.exp(v[:, :2])
                    correct.append(f)
                    out.writerow(
                        [model, corr, rate, name, y, f / y, f, 4 / y, err, full]
                    )
                if rate == 0:
                    assert np.ptp(correct) < 1e-13


def vectors(m):
    rng = np.random.default_rng(37502 + m)
    for name in ["regular", "rare"]:
        if name == "regular":
            p = rng.uniform(0.005, 0.035, (32, 2 * m))
        else:
            # Each link pairs a nearly clean and a nearly flipped input.
            p = np.empty((32, 2 * m))
            p[:, ::2] = rng.uniform(1e-7, 3e-7, (32, m))
            p[:, 1::2] = 1 - rng.uniform(0.0008, 0.0012, (32, m))
        yield name, 2 * np.arcsin(np.sqrt(p))


def wide(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "links wires regime trial log_delivery fidelity peak_states transitions build_ns eval_ns rss analytic_error physical_error".split()
    )
    for m in (2, 4, 8, 16, 32, 64, 128):
        g, rows = circuit(m)
        for name, points in vectors(m):
            for trial in range(7):
                v, b, rss = events(exe, m, g, rows, points)
                if not trial:
                    err, full = verify(m, g, rows, v, points, False)
                out.writerow(
                    [
                        m,
                        m * 4,
                        name,
                        trial,
                        v[0, 0],
                        np.exp(v[0, 1] - v[0, 0]),
                        int(max(v[:, 2])),
                        int(max(v[:, 3])),
                        b,
                        np.median(v[:, 4]),
                        rss,
                        err,
                        full if m <= 4 else "",
                    ]
                )


if __name__ == "__main__":
    {"schedules": schedules, "wide": wide}[sys.argv[2]](Path(sys.argv[1]).resolve())
