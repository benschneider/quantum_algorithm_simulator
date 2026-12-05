"""Seeded circuits in the open nearest-neighbor chain supported by MpsReversePlan."""

import random
from dataclasses import dataclass
from pathlib import Path

from observable_windows import dense_input


@dataclass
class Fixture:
    name: str
    n: int
    layout: list
    gates: list
    terms: list
    points: list
    constant: float


def site_layout(labels):
    return [
        labels[q : q + 2] if q % 4 == 0 else labels[q : q + 2][::-1]
        for q in range(0, len(labels), 2)
    ]


def mixed(n, depth, seed, shuffled=False):
    rng = random.Random(seed)
    labels = list(range(n))
    rng.shuffle(labels)
    gates = []
    for layer in range(depth):
        # Independent local sequences and randomized control direction on each edge.
        for w in labels:
            fixed = rng.choice(["h", "s", "phase"])
            op = (fixed, w, rng.uniform(-2.1, 2.1)) if fixed == "phase" else (fixed, w)
            local = [("ry", w), op]
            if rng.getrandbits(1):
                local.reverse()
            gates.extend(local)
        for i in range(layer % 2, n - 1, 2):
            a, b = labels[i : i + 2]
            if rng.getrandbits(1):
                a, b = b, a
            gates.append((rng.choice(["cx", "cz"]), a, b))
    if shuffled:
        rng.shuffle(gates)
    terms = []
    for i, w in enumerate(labels):
        terms.append((rng.uniform(-1.0, 1.0), ((w, rng.choice("XYZ")),)))
        if i + 1 < n and i % 2 == 0:
            terms.append(
                (
                    rng.uniform(-1.0, 1.0),
                    ((w, rng.choice("XYZ")), (labels[i + 1], rng.choice("XYZ"))),
                )
            )
    # Two distinct parameter bindings. Explicit zero slots still require derivatives.
    r = sum(g[0] == "ry" for g in gates)
    points = [
        [0.0 if (j + p) % 19 == 0 else rng.uniform(-1.8, 1.8) for j in range(r)]
        for p in range(2)
    ]
    family = "shuffled" if shuffled else "brickwork"
    return Fixture(
        f"{family}-{n}-d{depth}-s{seed}",
        n,
        site_layout(labels),
        gates,
        terms,
        points,
        -0.125,
    )


def ising(sparse=False):
    n = 512
    gates = []
    for layer in range(3):
        for q in range(n):
            gates.extend([("ry", q), ("phase", q, 0.27 + 0.07 * q + 0.11 * layer)])
        gates.extend(("cz", q, q + 1) for q in range(n - 1))
    terms = [(-0.7, ((q, "X"),)) for q in range(n)]
    terms.extend((-1.0, ((q, "Z"), (q + 1, "Z"))) for q in range(n - 1))
    angles = [v for _, _, v in dense_input(n)]
    if sparse:
        angles = [v if i % n == 256 else 0.0 for i, v in enumerate(angles)]
    return Fixture(
        "ising-512-" + ("sparse" if sparse else "all-active"),
        n,
        site_layout(list(range(n))),
        gates,
        terms,
        [angles],
        0.0,
    )


def fixtures():
    return [
        ising(True),
        ising(),
        mixed(512, 2, 83),
        mixed(512, 2, 197),
        mixed(512, 2, 311, shuffled=True),
        mixed(12, 10, 71),
        mixed(8, 3, 107, shuffled=True),
    ]


def write_fixture(fixture, path: Path):
    lines = [
        f"{fixture.n} {fixture.constant}",
        " ".join(str(w) for pair in fixture.layout for w in pair),
    ]
    for gate in fixture.gates:
        lines.append(" ".join(map(str, gate)))
    for weight, ops in fixture.terms:
        lines.append(
            "term "
            + " ".join(
                [repr(weight)] + [str(part) for wire_op in ops for part in wire_op]
            )
        )
    path.write_text("\n".join(lines) + "\n")
