"""Extract uniform translations and verify the remaining joint distribution."""

import csv
import random
from pathlib import Path
import sys
import numpy as np
from joint import physical
from joint_sampling import sample
from latent import run, expand, addresses
from latent_compare import dual, project
from latent_diagnosis import reference


def fixture(n, h, phase=False):
    rng = random.Random(37200 + n * 100 + h)
    r = n - h
    logical = []
    for i in range(0, r, 2):
        logical.extend(
            [("Y", [i]), ("X", [i + 1]), ("Z", [i, i + 1]), ("X", [i]), ("Y", [i + 1])]
        )
    g = [
        f"R {k} 1 " + " ".join(axis + str(j) for j in sites)
        for k, (axis, sites) in enumerate(logical)
    ]
    if phase:
        g += [f"H {j}" for j in range(0, r, 2)]
    g += [f"H {j}" for j in range(r, n)]
    rows = [1 << i for i in range(n)]
    for _ in range(10 * n):
        a, b = rng.sample(range(n), 2)
        rows[b] ^= rows[a]
        g.append(f"C {a} {b}")
    cols = [project(1 << j, rows) for j in range(n)]
    return g, logical, dual(cols, n)


def rank(masks):
    p = {}
    for x in masks:
        while x:
            j = x.bit_length() - 1
            if j not in p:
                p[j] = x
                break
            x ^= p[j]
    return len(p)


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width free phase planned strict computed largest logical_error physical_error".split()
    )
    for n in (8, 12, 16, 32, 64, 128):
        rows = [[i] for i in range(n)]
        for h in sorted({0, n // 2, n - 4, n}):
            for phase in (False, True) if h < n else (False,):
                g, logical, inv = fixture(n, h, phase)
                pts = np.random.default_rng(37202 + n + h).uniform(
                    -2, 2, (8, max(1, len(logical)))
                )
                result = run(exe, n, g, rows, pts, uniform=True)
                strict = run(exe, n, g, rows, pts)
                if result is None:
                    assert phase
                    out.writerow(
                        [n, h, int(phase), 0, int(strict is not None), "", "", "", ""]
                    )
                    continue
                fair, offset, basis, ts = result
                assert fair == h
                if strict is not None:
                    assert result[1:] == strict
                r = n - h
                active = len(basis) - h
                us = [project(b[0], inv) for b in basis[active:]]
                assert all(x % (1 << r) == 0 for x in us) and rank(us) == h
                assert all(
                    all(t == [0.5, 0.5] for t in tables[active:]) for tables in ts
                )
                err = full = 0.0
                for q, (params, t) in enumerate(zip(pts, ts)):
                    pairs = []
                    for i in range(0, r, 2):
                        seq = [
                            (axis, sites, theta)
                            for (axis, sites), theta in zip(logical, params)
                            if sites[0] in (i, i + 1)
                        ]
                        if phase:
                            gates = [
                                f"R {k} 1 " + " ".join(a + str(j - i) for j in sites)
                                for k, (a, sites, v) in enumerate(seq)
                            ] + ["H 0"]
                            pairs.append(
                                physical(2, gates, [[0], [1]], [v for a, s, v in seq])
                            )
                        else:
                            pairs.append(reference([i, i + 1], seq))
                    # Project out the uniform logical directions. Each
                    # remaining factor covers a union of complete pairs.
                    seen = set()
                    for b, table in zip(basis[:active], t):
                        bs = [project(x, inv[:r]) for x in b]
                        ids = [
                            i
                            for i in range(r // 2)
                            if any(x >> (2 * i) & 3 for x in bs)
                        ]
                        assert (
                            seen.isdisjoint(ids)
                            and len(bs) == 2 * len(ids)
                            and rank(bs) == len(bs)
                        )
                        seen.update(ids)
                        vals = [v ^ project(offset, inv[:r]) for v in addresses(bs)]
                        ref = np.prod(
                            [pairs[i][[(v >> (2 * i)) & 3 for v in vals]] for i in ids],
                            axis=0,
                        )
                        err = max(err, max(abs(ref - table)))
                    assert len(seen) == r // 2
                    if n <= 16 and q < 2:
                        full = max(
                            full,
                            max(
                                abs(
                                    expand(n, offset, basis, t)
                                    - physical(n, g, rows, params)
                                )
                            ),
                        )
                assert max(err, full) < 1e-11
                out.writerow(
                    [
                        n,
                        h,
                        int(phase),
                        1,
                        int(strict is not None),
                        sum((1 << len(b)) - 1 for b in basis) - h,
                        max(map(len, basis)),
                        err,
                        full if n <= 16 else "",
                    ]
                )


def mixed(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("width trial free strict computed error".split())
    rng = random.Random(37203)
    for n in [4, 8, 12]:
        for t in range(64):
            g = []
            for k in range(24):
                a, b = rng.sample(range(n), 2)
                g.append(
                    rng.choice([f"H {a}", f"S {a}", f"D {a}", f"X {a}", f"C {a} {b}"])
                )
                if k < t % 13:
                    g.append(
                        f"R {k % 4} -0.7 {rng.choice('XYZ')}{a} {rng.choice('XYZ')}{b}"
                    )
            rows = [rng.sample(range(n), rng.randrange(n + 1)) for _ in range(6)]
            pts = np.random.default_rng(37204 + n * 100 + t).uniform(-2, 2, (8, 4))
            fair, offset, basis, tables = run(exe, n, g, rows, pts, uniform=True)
            strict = run(exe, n, g, rows, pts)
            err = max(
                max(abs(expand(6, offset, basis, v) - physical(n, g, rows, p)))
                for v, p in zip(tables, pts)
            )
            assert err < 1e-11
            out.writerow(
                [
                    n,
                    t,
                    fair,
                    int(strict is not None),
                    sum((1 << len(b)) - 1 for b in basis) - fair,
                    err,
                ]
            )


def bench(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width free trial build_ns prep_ns sample_ns digest rss factors largest computed direct_groups lookup".split()
    )
    for n, h in [(32, 16), (64, 32), (128, 0), (128, 64), (128, 124), (128, 128)]:
        g, seq, _ = fixture(n, h)
        p = np.random.default_rng(37205 + n + h).uniform(-1, 1, max(1, len(seq)))
        rows = [[i] for i in range(n)]
        digest = None
        for trial in range(7):
            v, rss, lines = sample(
                exe, n, g, rows, p, 0.01, 65536, "uniform_bench", 1 << 20
            )
            info = list(map(int, lines[0].split()))
            info[2] -= h
            if digest is None:
                digest = v[-1]
            assert v[-1] == digest
            out.writerow([n, h, trial, *v, rss, *info])
        if not h:
            v, _, _ = sample(exe, n, g, rows, p, 0.01, 65536, "linear_bench", 1 << 20)
            assert v[-1] == digest


if __name__ == "__main__":
    {"check": check, "mixed": mixed, "bench": bench}[sys.argv[2]](
        Path(sys.argv[1]).resolve()
    )
