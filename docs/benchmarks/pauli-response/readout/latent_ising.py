"""Conditional bond sampler for a classical zero-field Ising ladder."""

import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from joint import physical


def fixture(n, model):
    rng = np.random.default_rng(37606 + n)
    # rung then two rails leading to the next column
    edges = []
    for i in range(n):
        edges.append((2 * i, 2 * i + 1))
        if i < n - 1:
            edges.extend([(2 * i, 2 * i + 2), (2 * i + 1, 2 * i + 3)])
    k = rng.uniform(0.4, 1.2, len(edges))
    if model == "random":
        k *= rng.choice([-1, 1], len(k))
    if model == "frustrated":
        k += 1.0
        k[2::3] *= -1
    # angle gives probability of disagreement 1/(1+exp(2K)).
    theta = np.r_[2 * np.arctan(np.exp(-k)), np.pi / 2]
    g = [f"R {i} 1 Y{i}" for i in range(len(theta))]
    rows = [[3 * i + j for j in range(4)] for i in range(n - 1)]
    for i in range(n):
        top = [len(k), *range(1, 3 * i, 3)]
        rows.extend([top, top + [3 * i]])
    return edges, k, g, rows, theta


def transfer(k):
    # Four spin assignments per column. Independent of edge parity construction.
    s = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]])
    rung = s[:, 0] * s[:, 1]
    rail = s[:, None, :] * s[None, :, :]
    start = np.exp(k[0] * rung)
    mats = [
        np.exp(rail @ k[j : j + 2] + k[j + 2] * rung[None, :])
        for j in range(1, len(k), 3)
    ]
    fwd = [start / start.sum()]
    mark = fwd[0] * s[:, 0]
    logz = np.log(start.sum())
    for t in mats:
        a = fwd[-1] @ t
        logz += np.log(a.sum())
        mark = mark @ t / a.sum()
        fwd.append(a / a.sum())
    end = mark @ s[:, 1]
    back = [np.ones(4)]
    for t in mats[::-1]:
        a = t @ back[-1]
        back.append(a / a.sum())
    back = back[::-1]
    corr = []
    for i, (a, b) in enumerate(zip(fwd, back)):
        p = a * b
        corr.append((p @ rung) / p.sum())
        if i < len(mats):
            q = a[:, None] * mats[i] * back[i + 1][None, :]
            corr.extend(np.sum(q[:, :, None] * rail, axis=(0, 1)) / q.sum())
    return logz, np.array(corr), end


def run(exe, n, g, rows, theta, count, raw):
    with tempfile.TemporaryDirectory() as d:
        path, r, p = [Path(d) / s for s in ("g", "r", "p")]
        path.write_text("\n".join([str(len(theta)), "Z0", *g]))
        r.write_text("".join(" ".join(map(str, row)) + "\n" for row in rows))
        np.savetxt(p, theta)
        with tempfile.TemporaryFile(mode="w+t") as out:
            with subprocess.Popen(
                [
                    exe,
                    path,
                    str(len(theta)),
                    "condition",
                    r,
                    p,
                    str(n - 1),
                    str(count),
                    "raw" if raw else "bench",
                ],
                stdout=out,
            ) as proc:
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                assert not proc.returncode
            rss = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
            out.seek(0)
            *data, last = out.read().splitlines()
            y, *info = last.split()
            return float(y), list(map(int, info)), rss, data


def brute(n, edges, k):
    v = np.arange(1 << (2 * n))
    log = sum(c * (1 - 2 * (((v >> i) ^ (v >> j)) & 1)) for (i, j), c in zip(edges, k))
    p = np.exp(log)
    return p / p.sum(), np.log(p.sum())


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "columns model log_accept logZ logZ_error posterior_error probes max_mean_error band energy_per_bond expected_energy_per_bond dense_error".split()
    )
    count = 32768
    for n in [3, 5, 16, 32, 64, 80]:
        for model in ["positive", "random", "frustrated"]:
            edges, k, g, rows, theta = fixture(n, model)
            y, _, _, data = run(exe, n, g, rows, theta, count, True)
            z, ref, end = transfer(k)
            logz = y + np.log(2) + np.log(2 * np.cosh(k)).sum()
            err = abs(logz - z)
            assert err < 1e-10
            basis, probs = map(json.loads, data[:2])
            means_by_mask = {
                sum(w << (64 * i) for i, w in enumerate(words)): p0 - p1
                for (words,), (p0, p1) in zip(basis, probs, strict=True)
            }
            assert len(means_by_mask) == len(theta)
            expected_masks = [
                sum(1 << i for i, r in enumerate(rows) if j in r)
                for j in range(len(theta))
            ]
            posterior = [means_by_mask[m] for m in expected_masks]
            posterr = max(abs(np.r_[ref, 0.0] - posterior))
            assert posterr < 1e-11
            data = data[2:]
            vals = np.array([list(map(int, x.split())) for x in data], dtype="<u8")
            raw = np.unpackbits(vals.view(np.uint8), axis=1, bitorder="little")
            assert len(raw) == count and not raw[:, : n - 1].any()
            spin = 1 - 2 * raw[:, n - 1 : n - 1 + 2 * n].astype(np.int8)
            corr = np.array([(spin[:, i] * spin[:, j]).mean() for i, j in edges])
            means = np.r_[corr, (spin[:, 0] * spin[:, -1]).mean(), spin.mean(axis=0)]
            target = np.r_[ref, end, np.zeros(2 * n)]
            delta = abs(target - means)
            band = max(delta / (np.sqrt(48 * (1 - target**2) / count) + 32 / count))
            assert band < 1
            dense = ""
            if n <= 5:
                p, z0 = brute(n, edges, k)
                full = physical(len(theta), g, rows, theta)[:: 1 << (n - 1)]
                dense = max(abs(p - full / full.sum()))
                assert (
                    dense < 1e-12
                    and abs(z0 - z) < 1e-12
                    and abs(np.log(full.sum()) - y) < 1e-12
                )
                idx = raw[:, n - 1 : n - 1 + 2 * n] @ (1 << np.arange(2 * n))
                hist = np.bincount(idx, minlength=len(p)) / count
                assert (
                    max(
                        abs(hist - p) / (np.sqrt(48 * p * (1 - p) / count) + 16 / count)
                    )
                    < 1
                )
            out.writerow(
                [
                    n,
                    model,
                    y,
                    z,
                    err,
                    posterr,
                    len(delta),
                    max(delta),
                    band,
                    -k @ corr / len(k),
                    -k @ ref / len(k),
                    dense,
                ]
            )


def bench(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "columns model trial log_accept states transitions edges build_ns prep_ns marginal_ns sample_ns digest rss".split()
    )
    for n in (8, 16, 32, 64, 80):
        for model in ["random", "frustrated"]:
            _, _, g, rows, theta = fixture(n, model)
            d = None
            for trial in range(7):
                y, info, rss, _ = run(exe, n, g, rows, theta, 8192, False)
                if d is None:
                    d = info[-1]
                assert d == info[-1]
                out.writerow([n, model, trial, y, *info, rss])


if __name__ == "__main__":
    {"check": check, "bench": bench}[sys.argv[2]](Path(sys.argv[1]).resolve())
