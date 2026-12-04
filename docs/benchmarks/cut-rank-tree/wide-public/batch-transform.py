"""Measure public phase readout on embedded active graphs, with an exact Walsh oracle."""

import argparse
import csv
import hashlib
import random
import tempfile
from pathlib import Path

import numpy as np

from bench import normalized, residual_graph, run_one


# The first two rows preserve the logical graph, wire permutation, phase sequence
# and random address stream of the previous residual_work.py experiment.
CASES = {
    "ten-cycle": (
        16,
        16,
        160,
        4314,
        (1, 16, 32, 64, 128, 255, 256, 512, 1024, 2048, 2856, 2857, 4096, 8192, 16384),
    ),
    "random-eight": (
        17,
        17,
        241,
        7931,
        (1, 32, 64, 128, 256, 511, 512, 1024, 2048, 4096, 8192, 16384),
    ),
    "dense": (18, 18, 192, 1427, (1, 6, 64, 256, 512, 1024, 2048, 4096, 8192)),
    "dense-19": (19, 19, 192, 9973, (1, 64, 1024, 4096)),
    "pinned-remap": (19, 16, 223, 9019, (1, 6, 64, 256, 1024, 4096)),
    "disjoint": (16, 16, 165, 8719, (1, 6, 4096)),
    "mixed-Ry": (16, 16, 160, 4314, (6, 4096)),
}


# Compare embeddings in the old linear and wide graph planners. Holding the RNG
# state and physical-order ranks fixed gives identical logical gate/query bytes.
for width in (16, 64, 128):
    CASES[f"ten-cycle-{width}"] = (
        16,
        16,
        width,
        4314,
        (1, 32, 255, 256, 512, 1024, 2857, 4096),
    )


def make_case(name):
    active, free, n, seed, counts = CASES[name]
    rng = random.Random(seed)
    if name.startswith("ten-cycle-"):
        wide_wires = rng.sample(range(160), active)
        ranks = {q: i for i, q in enumerate(sorted(wide_wires))}
        wires = [ranks[q] * (n - 1) // (active - 1) for q in wide_wires]
    else:
        wires = rng.sample(range(n), active)
    phases = [rng.choice((1, 3, 5, 7)) for _ in wires]
    if name == "disjoint":
        edges = [(i, i + 1) for i in range(0, active, 2)]
    elif name in ("dense", "dense-19"):
        edges = [(i, j) for j in range(active) for i in range(j) if rng.randrange(2)]
    else:
        core = ("random", 8) if name == "random-eight" else ("cycle", 10)
        _, edges = residual_graph([core], active)
    gates = [f"H {q}" for q in wires]
    gates.extend(f"CZ {wires[i]} {wires[j]}" for i, j in edges)
    gates.extend(f"T {wires[i]}" for i, p in enumerate(phases) for _ in range(p))
    gates.extend(f"H {q}" for q in wires[:free])
    if name == "mixed-Ry":
        gates.append(f"Ry {wires[0]} 0.378")
    addresses = rng.sample(range(1 << active), 16384)[: max(counts)]
    physical = [
        sum(((a >> i) & 1) << w for i, w in enumerate(wires)) for a in addresses
    ]

    # Build the physical gate phases in computational basis order, including
    # pinned variables. Sum over just the free bits by an integer Walsh transform.
    x = np.arange(1 << active, dtype=np.int64)
    powers = sum(((x >> j) & 1) * p for j, p in enumerate(phases))
    powers += 4 * sum((x >> i) & (x >> j) & 1 for i, j in edges)
    slot, sign = powers % 4, np.where(powers & 4, -1, 1)
    sums = np.zeros((len(x), 4), dtype=np.int64)
    sums[x, slot] = sign
    for q in range(free):
        block = sums.reshape(-1, 2, 1 << q, 4)
        left, right = block[:, 0].copy(), block[:, 1]
        block[:, 0], block[:, 1] = left + right, left - right
    # Cross-check the integer result by directly summing compatible paths.
    for a in addresses[:3]:
        fixed = (x >> free) == (a >> free)
        character = np.ones(len(x), dtype=np.int64)
        for i in range(free):
            if a & (1 << i):
                character *= 1 - 2 * ((x >> i) & 1)
        weights = character * sign
        direct = [weights[fixed & (slot == k)].sum() for k in range(4)]
        assert np.array_equal(direct, sums[a])

    def value(a):
        return normalized(map(int, sums[a]), active + free)

    expected = np.array([value(a) for a in addresses])
    if name == "mixed-Ry":
        theta = float(np.float32(0.378)) * 0.5
        neighbors = np.array([value(a ^ 1) for a in addresses])
        expected = np.cos(theta) * expected + np.sin(theta) * neighbors * np.where(
            np.array(addresses) & 1, 1, -1
        )
    if name == "pinned-remap":
        spectator = next(i for i in range(n - 1, -1, -1) if i not in wires)
        q = wires[0]
        gates.extend([f"SWAP {spectator} {q}", f"X {wires[-1]}"])
        for i, a in enumerate(physical):
            swap = ((a >> spectator) ^ (a >> q)) & 1
            physical[i] = a ^ (swap << spectator) ^ (swap << q) ^ (1 << wires[-1])
            # Physical q now carries the old zero spectator.
            if i % 11 == 4:
                physical[i] ^= 1 << q
                expected[i] = 0
        physical[2], expected[2] = physical[0], expected[0]
    return n, gates, physical, expected, counts


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ("before", "after", "forced"):
        p.add_argument("--" + flag, type=Path)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--case", choices=CASES, action="append")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    workers = [
        (key, path.resolve())
        for key, path in vars(a).items()
        if key in ("before", "after", "forced") and path
    ]
    assert workers and a.repeats >= 1
    with tempfile.TemporaryDirectory() as d, a.out.open("w", newline="") as f:
        tmp = Path(d)
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "case register active free gates queries trial build route public_ms peak_MiB max_abs digest".split()
        )
        for name in a.case or CASES:
            n, gates, physical, expected, counts = make_case(name)
            (tmp / "g").write_text("\n".join(gates))
            for count in counts:
                (tmp / "q").write_text("\n".join(map(str, physical[:count])))
                digests = {}
                for trial in range(a.repeats):
                    offset = trial % len(workers)
                    for label, exe in workers[offset:] + workers[:offset]:
                        status, route, ms, _, rss, raw = run_one(
                            exe, n, tmp / "g", tmp / "q", tmp / "out"
                        )
                        assert status == "ok", (name, count, label, status)
                        vals = np.frombuffer(raw, dtype="<c16")
                        assert len(vals) == count
                        error = float(max(abs(vals - expected[:count])))
                        assert error < (5e-8 if name == "mixed-Ry" else 2e-12), (
                            name,
                            count,
                            label,
                            error,
                        )
                        digest = hashlib.sha256(raw).hexdigest()
                        assert (route, digest) == digests.setdefault(
                            label, (route, digest)
                        )
                        if name == "pinned-remap":
                            assert np.all(vals[4::11] == 0) and (
                                count < 3 or vals[2] == vals[0]
                            )
                        writer.writerow(
                            (
                                name,
                                n,
                                *CASES[name][:2],
                                len(gates),
                                count,
                                trial + 1,
                                label,
                                route,
                                ms,
                                round(rss, 4),
                                error,
                                digest,
                            )
                        )
                if (
                    "after" in digests
                    and "before" in digests
                    and digests["after"][0] == digests["before"][0]
                ):
                    assert digests["after"] == digests["before"]
                f.flush()


if __name__ == "__main__":
    main()
