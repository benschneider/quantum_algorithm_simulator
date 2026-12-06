"""Cross the same circuit with several request distributions.

Compute an affine envelope by relaxing each nonlinear or mixing target
to an independent bit. The image of the forward map is independent
of the backward equations used by the native kernel.
"""

from itertools import product
from pathlib import Path
import sys
import tempfile

import numpy as np
from monomial_transfer import measure, reference, save, QuantumState
from paths_transfer import generate


def envelope(w, gates):
    # columns contain the output directions of all independent choices.
    columns = []
    origin = 0
    for g, qs, _ in gates:
        target = 1 << qs[-1]
        if g in ("H", "Rx", "Ry", "CCNOT"):
            columns.append(target)  # independent XOR at target
        elif g in ("X", "Y"):
            origin ^= target
        elif g in ("CX", "CY", "SWAP"):
            control = 1 << qs[0]

            def transform(x):
                if g == "SWAP":
                    return (
                        x ^ (target | control)
                        if bool(x & target) != bool(x & control)
                        else x
                    )
                return x ^ target if x & control else x

            columns = [transform(x) for x in columns]
            origin = transform(origin)
    basis = {}
    for x in columns:
        while x:
            j = x.bit_length()
            if j not in basis:
                basis[j] = x
                break
            x ^= basis[j]
    permitted = np.array([origin], dtype=np.int64)
    for x in basis.values():
        permitted = np.r_[permitted, permitted ^ x]
    mask = np.zeros(1 << w, dtype=bool)
    mask[permitted] = True
    return mask, len(basis), len(columns) - len(basis)


def costed(addr, possible):
    # Reproduce only the deterministic grouping decision. Output
    # compatibility comes from the independent forward image.
    seen = []
    state = 73
    for j in range(256):
        state = (1664525 * state + 1013904223) % (1 << 32)
        start = j * len(addr) // 256
        span = (j + 1) * len(addr) // 256 - start
        a = addr[start + ((state >> 16) * span // 65536)]
        if possible[a]:
            seen.append(a)
    good = addr[possible[addr]]
    return len(set(good)) if len(seen) - len(set(seen)) >= 16 else len(good)


def fixtures(tmp, seeds):
    cases = {}
    for w, seed, f in product(
        (12, 16, 20),
        seeds,
        ("late", "small-spread-8", "small-tail-12", "full-spread-4"),
    ):
        gates = generate(w, f, seed, 192)
        state = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(state)
        v = state.get_vector()
        possible, d, free = envelope(w, gates)
        assert np.all(v[~possible] == 0)
        n = min(1 << w, 65536)
        rng = np.random.default_rng(seed + 137)
        p = abs(v) ** 2
        queries = {
            "uniform": rng.choice(len(v), n, replace=False),
            "supported": rng.choice(len(v), n, p=p / p.sum()),
            "repeated": np.resize(rng.choice(len(v), 32, p=p / p.sum()), n),
        }
        for mode, addr in queries.items():
            good = addr[possible[addr]]
            key = (
                w,
                seed,
                f,
                n,
                mode,
                d,
                free,
                len(good),
                len(np.unique(good)),
                costed(addr, possible),
            )
            dest = Path(tmp) / f"{w}-{seed}-{f}-{mode}"
            save(dest, w, gates, addr)
            cases[key] = dest, v[addr]
    return cases


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        cases = fixtures(
            tmp,
            {
                "screen": (1001, 1002),
                "confirm": (1021, 1022, 1023),
                "group": (1081, 1082, 1083),
                "final": (1121, 1122, 1123),
            }[sys.argv[3]],
        )
        measure(
            *sys.argv[1:3],
            cases,
            extra=(
                "distribution",
                "image_rank",
                "free",
                "compatible",
                "distinct",
                "costed",
            ),
        )
