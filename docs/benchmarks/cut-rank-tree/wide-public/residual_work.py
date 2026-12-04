"""Measure query-count admission on a tree with a small residual."""

import argparse
import csv
from pathlib import Path
import random
import struct
import tempfile

import numpy as np

from bench import normalized, residual_graph, run_one


def run(before, after, destination, direct=None, walsh=None, random_core=False):
    active, n = (17, 241) if random_core else (16, 160)
    rng = random.Random(7931 if random_core else 4314)
    wires = rng.sample(range(n), active)
    phase = [rng.choice((1, 3, 5, 7)) for _ in wires]
    _, edges = residual_graph([("random", 8) if random_core else ("cycle", 10)], active)
    gates = [f"H {q}" for q in wires]
    gates.extend(f"CZ {wires[i]} {wires[j]}" for i, j in edges)
    gates.extend(f"T {wires[i]}" for i, p in enumerate(phase) for _ in range(p))
    gates.extend(f"H {q}" for q in wires)
    # Exact Walsh transform of the four integer coefficient vectors.
    inputs = np.arange(1 << active)
    powers = sum(((inputs >> q) & 1) * p for q, p in enumerate(phase))
    powers += 4 * sum((inputs >> i) & (inputs >> j) & 1 for i, j in edges)
    sums = np.zeros((1 << active, 4), dtype=np.int64)
    sums[inputs, powers % 4] = np.where(powers & 4, -1, 1)
    for q in range(active):
        blocks = sums.reshape(-1, 2, 1 << q, 4)
        left, right = blocks[:, 0].copy(), blocks[:, 1]
        blocks[:, 0], blocks[:, 1] = left + right, left - right
    counts = (
        1,
        6,
        10,
        11,
        32,
        40,
        41,
        55,
        56,
        64,
        128,
        256,
        512,
        1024,
        1239,
        1240,
        2048,
        2856,
        2857,
        4096,
        8192,
        16384,
    )
    if random_core:
        counts = (1, 6, 32, 33, 256, 1024, 2048, 4096, 8192, 16384)
    addresses = rng.sample(range(1 << active), max(counts))
    expected = [normalized(list(map(int, sums[a])), 2 * active) for a in addresses]
    physical = [
        sum(((a >> q) & 1) << w for q, w in enumerate(wires)) for a in addresses
    ]
    with tempfile.TemporaryDirectory() as d, destination.open("w", newline="") as f:
        tmp = Path(d)
        (tmp / "g").write_text("\n".join(gates))
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow("queries trial build route public_ms peak_MiB max_abs".split())
        for count in counts:
            (tmp / "q").write_text("\n".join(map(str, physical[:count])))
            results, routes = {}, {}
            builds = [("before", before), ("after", after)]
            if direct:
                builds.append(("direct", direct))
            if walsh:
                builds.append(("walsh", walsh))
            for trial in range(max(len(builds), 3)):
                for label, exe in (
                    builds[trial % len(builds) :] + builds[: trial % len(builds)]
                ):
                    status, route, ms, _, rss, raw = run_one(
                        exe, n, tmp / "g", tmp / "q", tmp / "out"
                    )
                    assert status == "ok", (label, count, status)
                    assert raw == results.setdefault(label, raw)
                    assert route == routes.setdefault(label, route)
                    vals = [complex(a, b) for a, b in struct.iter_unpack("<dd", raw)]
                    error = max(abs(a - b) for a, b in zip(vals, expected))
                    assert len(vals) == count and error < 1e-12
                    writer.writerow((count, trial + 1, label, route, ms, rss, error))
            if walsh and direct:
                assert routes["walsh"] == routes["direct"] == "CutRankTree"
                assert results["walsh"] == results["direct"]
            if direct and routes["after"] == routes["direct"] == "CutRankTree":
                assert results["direct"] == results["after"]
            if routes["after"] == routes["before"] == "Compact":
                assert results["before"] == results["after"]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("before", type=Path)
    p.add_argument("after", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--direct",
        type=Path,
        help="optional worker with the direct residual sum forced",
    )
    p.add_argument(
        "--walsh", type=Path, help="optional worker with the residual transform forced"
    )
    p.add_argument(
        "--random-core",
        action="store_true",
        help="use the independent 17-active, 241-wire random-core fixture",
    )
    args = p.parse_args()
    run(
        args.before.resolve(),
        args.after.resolve(),
        args.output,
        args.direct.resolve() if args.direct else None,
        args.walsh.resolve() if args.walsh else None,
        args.random_core,
    )
