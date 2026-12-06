"""Independent transfer-matrix oracle for a chain of pre-mixing CZPow links."""

import csv
from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from qulacs import gate
from factor_panel import circuit, QuantumState, reference, save


def fixture(parts, seed, n):
    w = 6 * parts
    gates = circuit(w, parts, seed, "before")
    split = next(
        i for i, (_, qs, _) in enumerate(gates) if len(set(x // 6 for x in qs)) > 1
    )
    links = gates[split : split + parts - 1]
    assert all(
        g == "CZPow" and qs == [6 * i, 6 * i + 6] for i, (g, qs, p) in enumerate(links)
    )
    phase = [np.exp(1j * np.pi * p) for _, _, p in links]
    states = [QuantumState(6) for _ in range(parts)]
    for g, qs, p in gates[:split]:
        reference((g, [x % 6 for x in qs], p)).update_quantum_state(states[qs[0] // 6])
    branches = []
    for s in states:
        pair = [s.copy(), s.copy()]
        gate.P0(0).update_quantum_state(pair[0])
        gate.P1(0).update_quantum_state(pair[1])
        branches.append(pair)
    begin = split + parts - 1
    for g, [q], p in gates[begin : begin + 2 * parts]:
        for state in branches[q // 6]:
            reference((g, [q % 6], p)).update_quantum_state(state)
    rng = np.random.default_rng(seed + 421)
    addr = np.zeros(n, dtype=np.uint64)
    for j, pair in enumerate(branches):
        a, b = [s.get_vector() for s in pair]
        # Proposal independent across sites. Includes uniform and
        # probability-biased local draws, not samples from the full state.
        prob = abs(a) ** 2 + abs(b) ** 2
        idx = rng.integers(64, size=n, dtype=np.uint64)
        idx[::2] = rng.choice(64, (n + 1) // 2, p=prob / prob.sum())
        addr |= idx << (6 * j)
        if j == 0:
            left, right = a[idx], b[idx]
        else:
            left, right = (
                a[idx] * (left + right),
                b[idx] * (left + phase[j - 1] * right),
            )
    values = left + right
    for g, (a, b), p in gates[begin + 2 * parts :]:
        if g == "CX":
            addr ^= ((addr >> a) & 1) << b
        else:
            assert g == "CZPow"
            values[((addr >> a) & (addr >> b) & 1) != 0] *= np.exp(1j * np.pi * p)
    if w <= 18:
        full = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(full)
        assert max(abs(full.get_vector()[addr] - values)) < 1e-13
    return gates, addr, values


def run(tmp, trace, worker):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "seed",
            "gates",
            "batch",
            "rep",
            "route",
            "bits",
            "residual",
            "groups",
            "prep",
            "max_rank",
            "ms",
            "peak_MiB",
            "max_abs",
            "relative_l2",
            "max_rel",
        ]
    )
    for parts, seed, n in product((2, 3, 4, 6, 8), (1411, 1412), (4096, 65536)):
        if n > 1 << (6 * parts):
            continue
        gates, addr, v = fixture(parts, seed, n)
        path = Path(tmp) / "fixture"
        save(path, 6 * parts, gates, addr)
        check = subprocess.run([trace, path, "auto"], capture_output=True, timeout=20)
        if check.returncode and b"diagnostic stopped before fallback" in check.stderr:
            out.writerow([6 * parts, seed, len(gates), n, "", "declined"] + [""] * 10)
            continue
        check.check_returncode()
        layout = check.stderr.decode().strip().split(",")
        metadata = layout[1:] if layout[0] == "layout" else [""] * 5
        for rep in range(3):
            line, body = subprocess.check_output(
                [worker, path, "auto"], timeout=20
            ).split(b"\n", 1)
            route, t, rss = line.decode().split(",")
            assert check.stdout.startswith(route.encode() + b",")
            x = np.frombuffer(body, dtype="<c16")
            assert x.shape == v.shape
            err = abs(v - x)
            l2 = np.linalg.norm(err) / np.linalg.norm(v)
            rel = err[v != 0] / abs(v[v != 0])
            if route in ("PartialPaths", "FactoredPaths", "ConstrainedPaths"):
                assert max(err) < 1e-13 and l2 < 1e-12 and max(rel) < 1e-8
            else:
                assert max(err) < 1e-6 and l2 < 1e-5
            out.writerow(
                [
                    6 * parts,
                    seed,
                    len(gates),
                    n,
                    rep,
                    route,
                    *metadata,
                    float(t) * 1000,
                    rss,
                    max(err),
                    l2,
                    max(rel),
                ]
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(tmp, *sys.argv[1:])
