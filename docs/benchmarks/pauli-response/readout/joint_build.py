"""Paired build and sampling measurements, with bitwise verification."""

import csv
from pathlib import Path
import sys

from joint import encoded, run, np
from joint_sampling import sample, fixtures


def cases():
    for n in (8, 32, 64, 128):
        g, r, _ = encoded(n, False)
        yield "encoded", n, g, r, len(g)
    g, r, _ = encoded(128, True)
    yield "bridge", 128, g, r, len(g)
    for count in (1, 4):
        # Every independent X pulse affects the first measured parity.
        g = [f"R {i % 3} 1 X{i}" for i in range(256)]
        yield f"rank256-{count}", 256, g, [list(range(j, 256)) for j in range(count)], 3
    # Long Clifford prefix with small mixed readouts.
    rng = np.random.default_rng(36410)
    g = []
    for i in range(1000):
        a, b = rng.choice(12, 2, replace=False)
        g.append(rng.choice([f"H {a}", f"C {a} {b}", f"S {b}"]))
        if i % 100 == 0:
            g.append(f"R {i % 3} -0.75 X{a} Y{b}")
    yield "deep", 12, g, [[i] for i in range(6)], 3
    # Repeated noncommuting rotations force nontrivial contraction.
    g = ["H 0", "C 0 1"]
    for i in range(48):
        op = ["Z0", "X0 Y1", "X1", "Y0", "Z1"][i % 5]
        g.append(f"R {i % 3} 0.25 {op}")
    yield "tied", 2, g, [[0], [1], [1, 0]], 3


def compare(exes, n, g, r, pts, rate):
    parts = []
    for exe in exes:
        groups, tables, _ = run(exe, n, g, r, pts, rate)
        a = np.array([v for ts in tables for t in ts for v in t])
        parts.append((groups, a))
    assert parts[0][0] == parts[1][0]
    assert np.array_equal(parts[0][1].view(np.uint64), parts[1][1].view(np.uint64))
    return len(parts[0][1])


def bench(exes):
    rng = np.random.default_rng(36411)
    total = 0
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "case n rows trial version count build_ns prep_ns sample_ns digest rss_bytes".split()
    )
    for label, n, g, r, m in cases():
        pts = rng.uniform(-1, 1, (32, m))
        total += compare(exes, n, g, r, pts, 0)
        digest = None
        for trial in range(9):
            for k in (trial % 2, 1 - trial % 2):
                count = 65536 if label == "encoded" and n == 128 else 1024
                met, rss, _ = sample(
                    exes[k], n, g, r, pts[0], 0.01, count, "bench", 1 << 20
                )
                if digest is None:
                    digest = met[-1]
                assert digest == met[-1]
                out.writerow([label, n, len(r), trial, k, count, *met, rss])
        # Check all packed words, including both words in the wide case.
        for b in (0, 1048576):
            a, c = [
                sample(exe, n, g, r, pts[0], 0.01, 1024, "raw", b)[2] for exe in exes
            ]
            assert a == c
    for _, n, g, r, a in fixtures():
        for rate in (0, 0.01, 0.87):
            total += compare(exes, n, g, r, rng.uniform(-2, 2, (16, len(a))), rate)
    print("bit-identical probabilities", total, file=sys.stderr)


if __name__ == "__main__":
    bench(list(map(lambda x: Path(x).resolve(), sys.argv[1:])))
