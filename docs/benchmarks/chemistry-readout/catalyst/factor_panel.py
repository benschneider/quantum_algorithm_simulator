"""A controlled bridge before or after local mixing, then an affine scramble."""

from itertools import product
from pathlib import Path
import tempfile
import sys
import numpy as np
from compatibility import generate, measure, save, reference, QuantumState


def circuit(w, parts, seed, bridge):
    # Local affine/phase circuits with a generic product prefix. An
    # optional inter-island CZPow chain can couple internal or output bits.
    rng = np.random.default_rng(seed)
    p = w // parts
    gates = []
    rest = []
    turns = []
    for i in range(parts):
        local = [
            (g, [q + i * p for q in qs], param)
            for g, qs, param in generate(p, "full", seed + 71 * i, 48)
        ]
        gates += local[:p]
        rest += local[p:]
        turns.extend(
            [
                ("H", [p * i], None),
                ("Ry", [p * i + 1], float(np.float32(rng.uniform(0.2, 1.5)))),
            ]
        )
    gates += rest
    links = [
        ("CZPow", [i * p, (i + 1) * p], float(np.float32(0.23)))
        for i in range(parts - 1)
    ]
    if bridge == "before":
        gates += links
    gates += turns
    if bridge == "after":
        gates += links
    if bridge != "none":
        for _ in range(3 * w):
            wires = list(map(int, rng.choice(w, 2, replace=False)))
            gates.append(("CX", wires, None))
        gates.append(("CZPow", [0, w - 1], float(np.float32(0.17))))
    return gates


def fixtures(tmp, panel):
    cases = {}
    sizes = (
        [(12, 2), (16, 2), (16, 4), (20, 4)]
        if panel == "screen"
        else [(14, 2), (15, 3), (18, 3), (20, 5)]
    )
    seeds = [1301, 1302] if panel == "screen" else [1321, 1322, 1323]
    for (w, parts), seed, bridge in product(sizes, seeds, ["none", "before", "after"]):
        gates = circuit(w, parts, seed, bridge)
        q = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(q)
        v = q.get_vector()
        rng = np.random.default_rng(seed + 73)
        for n in [512, 4096, min(1 << w, 65536)]:
            addr = rng.choice(len(v), n, replace=False)
            family = f"{parts}-{bridge}"
            dest = Path(tmp) / f"{w}-{seed}-{family}-{n}"
            save(dest, w, gates, addr)
            cases[w, seed, family, n] = dest, v[addr]
    return cases


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        measure(*sys.argv[1:3], fixtures(tmp, sys.argv[3]))
