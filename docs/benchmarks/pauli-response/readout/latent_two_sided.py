"""Stress the two-basis parity test on globally scrambled product coordinates."""

import csv
from pathlib import Path
import random
import sys
from time import perf_counter_ns

import numpy as np
from latent import run, expand
from latent_compare import compare, two_sided, dual
from latent_diagnosis import fixture
from joint import physical


def small():
    rng = random.Random(36701)
    maxerr = 0.0
    for trial in range(192):
        n = 2 + trial % 8

        def plan():
            while True:
                cols = [rng.getrandbits(n) for _ in range(n)]
                try:
                    dual(cols, n)
                    break
                except ValueError:
                    pass
            basis = []
            tables = []
            while cols:
                k = rng.randint(1, min(3, len(cols)))
                basis.append(cols[:k])
                cols = cols[k:]
                p = np.array([rng.randrange(0, 4) for _ in range(1 << k)], dtype=float)
                p[0] += 1
                tables.append(p / p.sum())
            return rng.getrandbits(n), basis, [tables]

        a = plan()
        b = a if trial % 4 == 0 else plan()
        (w, x, y), _, _, upper = two_sided(n, a, b)
        p, q = [expand(n, o, bs, t[0]) for o, bs, t in [a, b]]
        tv = abs(p - q).sum() / 2
        assert abs(x - y) / 2 <= tv + 1e-12 and tv <= upper + 1e-12
        assert (tv < 1e-12) == (abs(x - y) < 1e-12)
        signs = np.array([(-1) ** ((j & w).bit_count() % 2) for j in range(1 << n)])
        maxerr = max(maxerr, abs(signs @ p - x), abs(signs @ q - y))
    assert maxerr < 1e-12
    print(f"192 dense map checks passed, max mean error {maxerr}", file=sys.stderr)
    for cols in ([1, 1], [1], [1, 4]):
        try:
            dual(cols, 2)
        except ValueError:
            continue
        raise AssertionError("invalid map accepted")


def check(exe):
    small()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width trial bias common_declines probes reference_gap candidate_gap witness weight tv tv_upper ref_error compare_ns".split()
    )
    for n in (12, 48, 128):
        for trial in range(12):
            rng = random.Random(36702 + n * 100 + trial)
            rows = [[i] for i in range(n)]
            prep = [("Y", [j], np.pi / 2) for j in range(n)]
            # Physical uniform product versus a uniform or biased product in dense coordinates.
            gates = [f"R {j} 1 Y{j}" for j in range(n)]
            before = run(exe, n, gates, rows, np.full((1, n), np.pi / 2))
            _, _, inv, encode = fixture(rng, n)
            j = rng.choice([i for i in range(n) if inv[i].bit_count() > 1])
            for bias in (0.0, 0.04, 0.6):
                seq = prep.copy()
                seq[j] = ("Y", [j], np.arccos(bias))
                g, p = encode(seq)
                after = run(exe, n, g, rows, p)
                try:
                    compare(n, before, after)
                    decline = 0
                except ValueError as e:
                    assert "budget" in str(e)
                    decline = 1
                t = perf_counter_ns()
                (w, x, y), sides, count, upper = two_sided(n, before, after)
                elapsed = perf_counter_ns() - t
                err = max(abs(sides[0]), abs(sides[1] - bias), abs(y - x - bias))
                if bias:
                    assert w == inv[j]
                if n == 12:
                    full = physical(n, g, rows, p[0])
                    signs = np.array(
                        [
                            (-1) ** ((i & inv[j]).bit_count() % 2)
                            for i in range(len(full))
                        ]
                    )
                    err = max(err, np.max(abs(full - (1 + bias * signs) / len(full))))
                assert err < 1e-12 and upper + 1e-12 >= bias / 2
                out.writerow(
                    [
                        n,
                        trial,
                        bias,
                        decline,
                        count,
                        *sides,
                        hex(w),
                        w.bit_count(),
                        bias / 2,
                        upper,
                        err,
                        elapsed,
                    ]
                )


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
