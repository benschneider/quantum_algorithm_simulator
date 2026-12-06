"""Interleaved comparison on mixed circuits with controlled path counts."""

import sys
import tempfile

import numpy as np
from monomial_transfer import run, circuit


def generate(width, family, seed, depth):
    if family in ("late", "mixed", "full"):
        return circuit(width, family, seed, depth=depth)
    prep, order, n = family.split("-")
    gates = circuit(width, prep, seed, depth=depth)
    rng = np.random.default_rng(seed + 1301)
    for i in range(int(n)):
        name = ["H", "Rx", "Ry", "CCNOT"][i % 4]
        wires = list(
            map(int, rng.choice(width, 3 if name == "CCNOT" else 1, replace=False))
        )
        angle = float(np.float32(rng.uniform(-2, 2))) if name in ("Rx", "Ry") else None
        position = (
            len(gates)
            if order == "tail"
            else int(rng.integers(width + 1, len(gates) + 1))
        )
        gates.insert(position, (name, wires, angle))
    return gates


if __name__ == "__main__":
    families = ["late", "mixed", "full"] + [
        f"{prep}-{order}-{n}"
        for prep in ["small", "full"]
        for order in ["tail", "spread"]
        for n in [1, 4, 6, 8, 16]
    ]
    with tempfile.TemporaryDirectory() as tmp:
        if len(sys.argv) > 3:
            run(
                *sys.argv[1:3],
                tmp,
                widths=(12, 16, 20),
                baseline="sector" if sys.argv[3] == "sector" else "auto",
                seeds=(971, 972, 973)
                if sys.argv[3] in ("confirm", "sector")
                else (951, 952),
                families=["late", "small-spread-8", "full-spread-4", "mixed"],
                generate=generate,
            )
        else:
            run(
                *sys.argv[1:3],
                tmp,
                widths=(18,),
                seeds=(311, 312, 313),
                families=families,
                generate=generate,
                counts=(1, 256, 65536),
            )
