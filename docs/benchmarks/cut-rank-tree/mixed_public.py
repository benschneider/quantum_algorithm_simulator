"""Compare wide public dispatch with independent dense evolution on active wires."""

import argparse
import csv
from pathlib import Path
import random
from statistics import median
import subprocess
import tempfile

import numpy as np

ACTIVE, WIRES = 16, 151


def evolve(gates):
    basis = np.arange(1 << ACTIVE)
    v = np.zeros(len(basis), dtype=np.complex128)
    v[0] = 1
    for gate, q, arg in gates:
        if gate in ("CZ", "CX", "SWAP"):
            a, b = (basis >> q) & 1, (basis >> arg) & 1
            if gate == "CZ":
                v *= 1 - 2 * (a * b)
            elif gate == "CX":
                v = v[basis ^ (a << arg)]
            else:
                v = v[basis ^ ((a ^ b) << q) ^ ((a ^ b) << arg)]
        else:
            left = basis[(basis & (1 << q)) == 0]
            right = left | (1 << q)
            x, y = v[left], v[right]
            if gate == "H":
                v[left], v[right] = (x + y) / np.sqrt(2), (x - y) / np.sqrt(2)
            elif gate == "T":
                v[right] *= np.exp(1j * np.pi / 4)
            else:
                t = float(np.float32(arg)) / 2
                if gate == "Ry":
                    v[left], v[right] = (
                        np.cos(t) * x - np.sin(t) * y,
                        np.sin(t) * x + np.cos(t) * y,
                    )
                elif gate == "Rz":
                    v[left], v[right] = np.exp(-1j * t) * x, np.exp(1j * t) * y
                else:
                    raise ValueError(gate)
    assert abs(np.linalg.norm(v) - 1) < 1e-11
    return v


def workloads(rng):
    hadamards = [("H", q, None) for q in range(ACTIVE)]
    edges = [
        ("CZ", q, r)
        for q in range(ACTIVE)
        for r in range(q + 1, ACTIVE)
        if (q ^ r).bit_length() % 2 == 0
    ]
    rng.shuffle(edges)
    phases = [("T", q, None) for q in range(ACTIVE) if rng.randrange(3)]
    first = hadamards + phases + edges + hadamards
    a, b = rng.sample(range(ACTIVE), 2)
    yield "structured", first
    yield "terminal remap", first + [("CX", a, b), ("SWAP", a, b)]
    yield "one rotation", first + [("Ry", b, 0.271)]
    mixed = [("Ry", a, 0.271)]
    for _ in range(4 * ACTIVE):
        q, r = rng.sample(range(ACTIVE), 2)
        gate = rng.choice(("Ry", "Rz", "H", "T", "CX", "CZ", "SWAP"))
        arg = (
            r
            if gate in ("CX", "CZ", "SWAP")
            else rng.uniform(-3.0, 3.0)
            if gate in ("Rz", "Ry")
            else None
        )
        mixed.append((gate, q, arg))
    yield "mixed continuation", first + mixed
    yield "mixed from start", hadamards + mixed


def run(before, after, output):
    with tempfile.TemporaryDirectory() as temp, output.open("w", newline="") as data:
        tmp = Path(temp)
        writer = csv.writer(data, lineterminator="\n")
        writer.writerow(
            [
                "seed",
                "fixture",
                "route",
                "queries",
                "max_abs_error",
                "reference_peak",
                "previous_max_abs_error",
                "before_ms",
                "after_ms",
                "identical",
            ]
        )
        for seed in (42, 159, 311, 739):
            rng = random.Random(seed)
            wires = rng.sample(range(1, WIRES - 1), ACTIVE - 2) + [0, WIRES - 1]
            rng.shuffle(wires)
            spectator = next(q for q in range(WIRES) if q not in wires)
            indices = [0, 1, (1 << ACTIVE) - 1, 0] + rng.sample(range(1 << ACTIVE), 124)
            addrs = [
                sum((i >> q & 1) << w for q, w in enumerate(wires)) for i in indices
            ]
            (tmp / "queries").write_text("\n".join(map(str, addrs + [1 << spectator])))
            for name, gates in workloads(rng):
                lines = []
                for gate, q, arg in gates:
                    val = wires[arg] if gate in ("CX", "CZ", "SWAP") else arg
                    lines.append(
                        f"{gate} {wires[q]}" + (f" {val}" if val is not None else "")
                    )
                (tmp / "gates").write_text("\n".join(lines))
                expected = np.append(evolve(gates)[indices], 0.0)
                times = {before: [], after: []}
                errs, vectors, routes = {}, {}, {}
                for order in ((before, after), (after, before), (before, after)):
                    for worker in order:
                        report = subprocess.check_output(
                            [
                                worker,
                                str(WIRES),
                                tmp / "gates",
                                tmp / "queries",
                                tmp / "out",
                            ],
                            text=True,
                        )
                        route, ms = report.strip().split(",")
                        assert route == routes.setdefault(worker, route)
                        actual = np.fromfile(tmp / "out", dtype="<c16")
                        assert (
                            actual.shape == expected.shape
                            and actual[0] == actual[3]
                            and actual[-1] == 0
                        )
                        assert (
                            vectors.setdefault(worker, actual.tobytes())
                            == actual.tobytes()
                        )
                        times[worker].append(float(ms))
                        errs[worker] = max(abs(actual - expected))
                        assert errs[worker] < 2e-6, (name, route, errs[worker])
                specialized = name in ("structured", "terminal remap")
                assert (routes[after] == "CutRankTree") == specialized
                identical = vectors[before] == vectors[after]
                if not specialized:
                    assert identical and routes[before] == routes[after]
                writer.writerow(
                    [
                        seed,
                        name,
                        routes[after],
                        len(expected),
                        errs[after],
                        max(abs(expected)),
                        errs[before],
                        median(times[before]),
                        median(times[after]),
                        identical,
                    ]
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("before", type=Path)
    p.add_argument("after", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    run(args.before.resolve(), args.after.resolve(), args.output)
