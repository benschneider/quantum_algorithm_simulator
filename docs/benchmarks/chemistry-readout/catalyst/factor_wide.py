"""Wide oracle from local Qulacs states propagated forward through a shared suffix."""

import csv
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path
import numpy as np
from factor_panel import circuit, reference, save, QuantumState


def fixture(parts, seed, n):
    w = parts * 6
    gates = circuit(w, parts, seed, "after")
    split = next(
        i for i, (_, qs, _) in enumerate(gates) if len(set(x // 6 for x in qs)) > 1
    )
    states = [QuantumState(6) for _ in range(parts)]
    for g, qs, p in gates[:split]:
        reference((g, [x % 6 for x in qs], p)).update_quantum_state(states[qs[0] // 6])
    rng = np.random.default_rng(seed + 221)
    addr = np.zeros(n, dtype=np.uint64)
    values = np.ones(n, dtype=np.complex128)
    for j, state in enumerate(states):
        v = state.get_vector()
        p = abs(v) ** 2
        idx = rng.integers(64, size=n, dtype=np.uint64)
        idx[::2] = rng.choice(64, (n + 1) // 2, p=p / p.sum())
        addr |= idx << (6 * j)
        values *= v[idx]
    for g, (a, b), p in gates[split:]:
        if g == "CX":
            addr ^= ((addr >> a) & 1) << b
        else:
            assert g == "CZPow"
            values[((addr >> a) & (addr >> b) & 1) != 0] *= np.exp(1j * np.pi * p)
    if w <= 18:
        full = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(full)
        assert np.max(np.abs(full.get_vector()[addr] - values)) < 1e-13
    return gates, addr, values


def run(tmp, worker):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "seed",
            "gates",
            "batch",
            "rep",
            "route",
            "ms",
            "peak_MiB",
            "max_abs",
            "relative_l2",
            "max_rel",
            "nonzero",
        ]
    )
    for parts, seed, n in product((2, 3, 4, 6, 8), (1351, 1352), (4096, 65536)):
        if n > 1 << (6 * parts):
            continue
        gates, addr, v = fixture(parts, seed, n)
        path = Path(tmp) / "fixture"
        save(path, 6 * parts, gates, addr)
        for rep in range(3):
            data = subprocess.check_output([worker, path, "auto"], timeout=15)
            line, body = data.split(b"\n", 1)
            route, t, rss = line.decode().split(",")
            if parts > 3:
                assert route == "FactoredPaths", route
            x = np.frombuffer(body, dtype="<c16")
            assert x.shape == v.shape
            err = abs(v - x)
            l2 = np.linalg.norm(err) / np.linalg.norm(v)
            rel = err[v != 0] / abs(v[v != 0])
            if route in ("FactoredPaths", "ConstrainedPaths"):
                assert np.max(err) < 1e-13 and l2 < 1e-12 and np.max(rel) < 1e-9
            else:
                assert np.max(err) < 1e-6 and l2 < 1e-5
            out.writerow(
                [
                    6 * parts,
                    seed,
                    len(gates),
                    n,
                    rep,
                    route,
                    float(t) * 1000,
                    rss,
                    max(err),
                    l2,
                    max(rel),
                    np.count_nonzero(v),
                ]
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(tmp, sys.argv[1])
