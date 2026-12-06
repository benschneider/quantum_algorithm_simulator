"""Blinded comparison of two model distributions under a random binary encoder."""

import csv
import random
import sys
from pathlib import Path
from time import perf_counter_ns

import numpy as np
from joint import physical
from latent import run
from latent_compare import bits, combine, compare, dual, project


def fixture(rng, n):
    while True:
        columns = [rng.getrandbits(n) for _ in range(n)]
        try:
            inverse = dual(columns, n)
            break
        except ValueError:
            pass
    order = rng.sample(range(n), n)
    blocks = []
    while order:
        k = rng.randint(1, 3)
        blocks.append(order[:k])
        order = order[k:]
    # Additional diagonal Clifford dressing with random CZ gates.
    edges = [rng.sample(range(n), 2) for _ in range(2 * n)]

    def encode(seq):
        out = []
        for axis, sites, angle in seq:
            support = sum(1 << i for i in sites)
            x = combine(columns, support) if axis in "XY" else 0
            z = combine(inverse, support) if axis in "ZY" else 0
            phase = len(sites) if axis == "Y" else 0
            for i, j in edges:
                a, b = (x >> i) & 1, (x >> j) & 1
                z ^= (a << j) ^ (b << i)
                phase += 2 * a * b
            sign = (phase - (x & z).bit_count()) % 4
            assert sign in (0, 2)
            words = [
                "IXZY"[((x >> i) & 1) + 2 * ((z >> i) & 1)] + str(i)
                for i in bits(x | z)
            ]
            out.append(f"R {len(out)} {1 - sign} " + " ".join(words))
        return out, np.array([[v for _, _, v in seq]])

    return blocks, columns, inverse, encode


def reference(sites, seq):
    gates = []
    angles = []
    for axis, ws, v in seq:
        if set(ws).intersection(sites):
            gates.append(
                f"R {len(gates)} 1 " + " ".join(axis + str(sites.index(j)) for j in ws)
            )
            angles.append(v)
    return physical(len(sites), gates, [[j] for j in range(len(sites))], angles)


def mean(p, m):
    return sum((-1 if (i & m).bit_count() % 2 else 1) * v for i, v in enumerate(p))


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width trial edit blocks merged affected expected witness weight before after ref_error compare_ns".split()
    )
    for n in (12, 48, 128):
        for trial in range(12):
            rng = random.Random(36600 + 100 * n + trial)
            blocks, cols, inv, encode = fixture(rng, n)
            touched = rng.sample(range(len(blocks)), 3)
            a, b, c = [rng.choice(blocks[i]) for i in touched]
            theta = rng.uniform(0.35, 1.25)
            rows = [[j] for j in range(n)]
            for uniform in (False, True):
                prep = [
                    ("Y", [j], np.pi / 2 if uniform else rng.uniform(0.15, 1.35))
                    for j in range(n)
                ]
                prep += [
                    ("X", [x, y], rng.uniform(0.2, 1.1))
                    for block in blocks
                    for x, y in zip(block, block[1:])
                ]
                end = [("X", [a], np.pi / 2)] if uniform else []
                base = prep + end
                g0, p0 = encode(base)
                before = run(exe, n, g0, rows, p0)
                # Scoring labels are never passed to compare().
                mapping = []
                for factor in before[1]:
                    ids = {j for v in factor for j in bits(project(v, inv))}
                    mapping.append(
                        next(i for i, block in enumerate(blocks) if set(block) == ids)
                    )
                assert sorted(mapping) == list(range(len(blocks)))
                pulse = ("X", [a, b], theta)
                cases = (
                    [
                        ("pair", base + [pulse], 2),
                        ("local", base + [("Y", [a], theta)], 1),
                        ("late_phase", base + [("Z", [a, b], theta)], 0),
                        ("cancel", base + [pulse, ("X", [a, b], -theta)], 0),
                        ("zero", base + [("X", [a, b], 0.0)], 0),
                    ]
                    if not uniform
                    else [
                        ("triple_only", prep + [("Z", [a, b, c], theta)] + end, 3),
                    ]
                )
                for name, seq, k in cases:
                    g1, p1 = encode(seq)
                    after = run(exe, n, g1, rows, p1)
                    t = perf_counter_ns()
                    scores, (w, v0, v1), groups = compare(n, before, after)
                    elapsed = perf_counter_ns() - t
                    found = {mapping[i] for i, s in enumerate(scores) if s > 1e-10}
                    assert found == set(touched[:k]), (n, trial, name, scores)
                    merged = sum(len(g) for g in groups if len(g) > 1)
                    # Independent Qulacs predictions across the touched region and spectators.
                    partition = [sum([blocks[i] for i in touched], [])] + [
                        block for i, block in enumerate(blocks) if i not in touched
                    ]
                    err = 0.0
                    for seq0, val, g, p in [(base, v0, g0, p0), (seq, v1, g1, p1)]:
                        prediction = 1.0
                        for sites in partition:
                            m = project(w, [cols[j] for j in sites])
                            prediction *= mean(reference(sites, seq0), m)
                        err = max(err, abs(prediction - val))
                        if n == 12:
                            prediction = mean(physical(n, g, rows, p[0]), w)
                            err = max(err, abs(prediction - val))
                    if uniform:
                        assert w == inv[a] ^ inv[b] ^ inv[c]
                        err = max(err, abs(abs(v1 - v0) - np.sin(theta)))
                    assert err < 1e-10
                    out.writerow(
                        [
                            n,
                            trial,
                            name,
                            len(blocks),
                            merged,
                            len(found),
                            k,
                            hex(w),
                            w.bit_count(),
                            v0,
                            v1,
                            err,
                            elapsed,
                        ]
                    )


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
