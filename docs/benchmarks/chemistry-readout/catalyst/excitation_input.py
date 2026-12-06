"""Projected local Hamiltonian on a ring, sparse input and polynomial reference."""

import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parent


def energy(theta, k):
    n = theta.shape[1]
    c, s = np.cos(theta.T / 2), np.sin(theta.T / 2)
    # p[j] gives the probability of j occupied sites in the prefix.
    p = np.zeros((k + 1, len(theta)))
    p[0] = 1
    v = np.zeros_like(p)
    middle = p.copy()
    prev = p

    def add(poly, w):
        out = poly * (c[w] ** 2)
        out[1:] += poly[:-1] * (s[w] ** 2)
        return out

    def hop(w, j):
        return -(1 + w % 5) / 8 * c[w] * s[w] * c[j] * s[j]

    for w in range(n):
        v = add(v, w)
        v[1:] += ((w % 7 + 1) / 8 * s[w] ** 2) * p[:-1]
        if w:
            v[1:] += hop(w - 1, w) * prev[:-1]
        prev, p = p, add(p, w)
        if 0 < w < n - 1:
            middle = add(middle, w)
    return v[k] + hop(n - 1, 0) * middle[k - 1]


def reference(n, k):
    rng = np.random.default_rng(374 + n + k)
    angles = rng.normal(0, 2 * np.sqrt(k / n), (32, n))
    angles[0] = 0
    angles[1] = 0
    angles[1, -k:] = np.pi
    angles[2] = np.pi / 2
    angles[3] = 2 * np.arcsin(np.sqrt(k / n))
    # Equal-coefficient superposition of states differing by one end-to-end hop.
    angles[4] = 0
    angles[4, 1:k] = np.pi
    angles[4, [0, n - 1]] = np.pi / 2
    shifts = np.eye(n) * np.pi / 2
    x = angles[:, None, :] + np.vstack([np.zeros(n), shifts, -shifts])
    y = energy(x.reshape(-1, n), k).reshape(len(angles), 2 * n + 1)
    return angles, np.column_stack((y[:, 0], (y[:, 1 : n + 1] - y[:, n + 1 :]) * 0.5))


def check_reference():
    # Independent brute-force full state on a small register.
    n = 6
    for k in (1, 2, 3):
        angles, _ = reference(n, k)
        expect = energy(angles, k)
        x = np.arange(1 << n)
        mask = (x[:, None] >> np.arange(n)) % 2
        for a, ref in zip(angles, expect):
            v = np.prod(np.where(mask, np.sin(a / 2), np.cos(a / 2)), axis=1) * (
                mask.sum(axis=1) == k
            )
            h = np.zeros_like(v)
            for i in range(n):
                j = (i + 1) % n
                h += (i % 7 + 1) / 8 * mask[:, i] * v
                h -= (
                    (i % 5 + 1)
                    / 16
                    * (mask[:, i] != mask[:, j])
                    * v[x ^ (1 << i) ^ (1 << j)]
                )
            assert abs(v @ h - ref) < 1e-13


def save(name, rows):
    with (HERE / name).open("w") as f:
        writer = csv.DictWriter(f, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def run(worker, path):
    check_reference()
    times = []
    summary = []
    for n in (16, 32, 64):
        for k in (2, 3):
            d = math.comb(n, k)
            layouts = ["sparse", "dense"] if d <= 5000 else ["sparse"]
            ps, ref = reference(n, k)
            inp = path / "angles"
            ps.astype("<f8").tofile(inp)
            common = None
            for rep in range(5):
                for layout in layouts[:: (-1) ** rep]:
                    r, x = json.loads(
                        subprocess.check_output([worker, str(n), str(k), layout, inp])
                    )
                    assert r["d"] == d
                    assert r["coefficients"] == d + n * math.comb(n - 2, k - 1)
                    y = np.array([[a, *g] for a, g in x])
                    if common is None:
                        common = y
                    assert np.array_equal(y, common) and y.shape == ref.shape
                    err = abs(y - ref)
                    assert err.max() < 1e-11
                    times.append(
                        dict(
                            **r,
                            rep=rep,
                            dense_bytes=8 * d * d,
                            energies=len(err),
                            gradients=err[:, 1:].size,
                            max_energy_error=err[:, 0].max(),
                            max_gradient_error=err[:, 1:].max(),
                        )
                    )
            for layout in layouts:
                rows = [
                    r for r in times if (r["n"], r["k"], r["layout"]) == (n, k, layout)
                ]
                r = dict(rows[0])
                del r["rep"]
                for field in (
                    "setup_ms",
                    "single_us",
                    "batch_us",
                    "setup_rss_MiB",
                    "rss_MiB",
                ):
                    r[field] = np.median([x[field] for x in rows])
                summary.append(r)
    save("excitation_input.csv", summary)
    save("excitation_input_times.csv", times)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        if len(sys.argv) > 1:
            worker = Path(sys.argv[1]).resolve()
        else:
            sys.path.insert(0, str(HERE.parents[1] / "mixed-boundary"))
            from run import build

            worker = build(
                path, HERE / "excitation_input.rs", extra_crates=("libc", "serde_json")
            )
        run(worker, path)
