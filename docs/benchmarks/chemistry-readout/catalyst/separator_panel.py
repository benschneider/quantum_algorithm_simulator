"""Change cross-group links while keeping the preparations and output scramble fixed."""

from itertools import product, combinations
import sys
import tempfile
from pathlib import Path
import numpy as np
from factor_panel import circuit, measure, QuantumState, reference, save


def coupled(w, parts, seed, shape):
    gates = circuit(w, parts, seed, "before")
    p = w // parts
    split = next(
        i for i, (_, qs, _) in enumerate(gates) if len(set(x // p for x in qs)) > 1
    )
    assert all(x[0] == "CZPow" for x in gates[split : split + parts - 1])
    local = gates[:split]
    turns = gates[split + parts - 1 : split + 3 * parts - 1]
    scramble = gates[split + 3 * parts - 1 :]
    links = [(i, i + 1) for i in range(parts - 1)]
    if shape == "one":
        links = [(0, 1)]
    if shape == "star":
        links = [(0, i) for i in range(1, parts)]
    if shape in ("clique", "dual"):
        links = list(combinations(range(parts), 2))
    edges = [("CZPow", [i * p, j * p], float(np.float32(0.23))) for i, j in links]
    if shape == "dual":
        edges.extend(
            ("CZPow", [i * p + 1, j * p + 1], float(np.float32(0.31))) for i, j in links
        )
    if shape == "interleaved":
        # Mix and scramble in two layers to spread dependencies over output bits.
        mid = len(scramble) // 2
        return (
            local + edges + turns[::2] + scramble[:mid] + turns[1::2] + scramble[mid:]
        )
    return local + edges + turns + scramble


SHAPES = ("one", "chain", "star", "clique", "dual", "interleaved")


def design(panel):
    if panel == "screen":
        return [(12, 3), (16, 4), (18, 3), (20, 4)], [1371, 1372]
    return [(15, 3), (16, 2), (18, 6), (20, 5)], [1391, 1392, 1393]


def fixtures(tmp, panel):
    cases = {}
    sizes, seeds = design(panel)
    for (w, parts), seed, shape in product(sizes, seeds, SHAPES):
        gates = coupled(w, parts, seed, shape)
        q = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(q)
        v = q.get_vector()
        rng = np.random.default_rng(seed + 73)
        for n in (512, min(1 << w, 65536)):
            addr = rng.choice(len(v), n, replace=False)
            family = f"{parts}-{shape}"
            path = Path(tmp) / f"{w}-{seed}-{family}-{n}"
            save(path, w, gates, addr)
            cases[w, seed, family, n] = path, v[addr]
    return cases


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        measure(*sys.argv[1:3], fixtures(tmp, sys.argv[3]))
