"""Compare ordinary circuit prefixes with Qulacs and the public automatic query."""

import csv
import random
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

import numpy as np
from qulacs import QuantumState, gate

from dynamic import parse

ARGS = ("Rx", "Ry", "Rz", "ZPow", "CRz", "CZPow", "CCZPow")
TWO = ("CX", "CY", "CZ", "SWAP", "CRz", "CZPow")
THREE = ("CCNOT", "CCZ", "CCZPow")
ONE = ("H", "X", "Y", "Z", "Rx", "Ry", "Rz", "ZPow")
FAMILIES = ("small", "medium", "late", "full", "mixed", "phase")


def circuit(width, kind, seed, initial=None, depth=None):
    rng = np.random.default_rng(seed)
    gates = []

    def add(name, sites=None):
        n = 3 if name in THREE else 2 if name in TWO else 1
        w = (
            list(map(int, rng.choice(width, n, replace=False)))
            if sites is None
            else sites
        )
        param = float(np.float32(rng.uniform(-1.9, 1.9))) if name in ARGS else None
        gates.append((name, w, param))

    rank = {
        "small": width // 3,
        "late": width // 3,
        "medium": 2 * width // 3,
        "full": width,
        "mixed": width,
        "phase": width,
    }[kind]
    if initial is not None:
        rank = initial
    for i in range(rank):
        add("H" if kind == "phase" else "Ry", [i])
    for i in range(rank, width):
        add("CX", [i % rank, i])
    pool = ["CX"] * 4 + [
        "SWAP",
        "X",
        "Y",
        "CY",
        "CZ",
        "Rz",
        "ZPow",
        "CRz",
        "CZPow",
        "CCZ",
        "CCZPow",
    ]
    if kind == "mixed":
        pool = [*ONE, *TWO, *THREE]
    if kind == "phase":
        pool = ["CX", "ZPow"]
    for _ in range(depth if depth is not None else (192 if width >= 18 else 64)):
        add(rng.choice(pool))
    if kind == "late":
        for _ in range(8):
            add(rng.choice(["H", "CCNOT", "Rx", "Ry"]))
    return gates


def reference(g):
    name, sites, a = g
    if name in ("H", "X", "Y", "Z", "SWAP", "CZ"):
        return getattr(gate, name)(*sites)
    if name == "CX":
        return gate.CNOT(*sites)
    if name in ("Rx", "Ry", "Rz"):
        return getattr(gate, name.upper())(sites[0], -a)
    if name == "CCNOT":
        return gate.TOFFOLI(*sites)
    if name == "CY":
        m = np.array([[0, -1j], [1j, 0]])
    else:
        t = np.pi if name == "CCZ" else a if name == "CRz" else np.pi * a
        m = np.diag([1, np.exp(1j * t)])
    op = gate.DenseMatrix(sites[-1], m)
    for i in sites[:-1]:
        op.add_control_qubit(i, 1)
    return op


def save(path, w, gates, addresses=()):
    with open(path, "w") as f:
        print(w, file=f)
        print(*addresses, file=f)
        for name, sites, p in gates:
            print(name, "-" if p is None else p, *sites, file=f)


def verify(exe, path, w, gates):
    save(path, w, gates)
    trace = w < 18
    buf = memoryview(
        subprocess.check_output([exe, path, "trace" if trace else "final"])
    )
    q = QuantumState(w)
    worst = 0.0
    for k, g in enumerate(gates):
        reference(g).update_quantum_state(q)
        if trace or k + 1 == len(gates):
            rank = int(np.frombuffer(buf, dtype="<u8", count=1)[0])
            v, buf = parse(buf, w)
            y = q.get_vector()
            err = np.linalg.norm(v - y)
            assert err < 1e-12, (w, g, k, err)
            worst = max(worst, err)
    assert len(buf) == 65536
    shots = np.frombuffer(buf, dtype="<u8", count=4096)
    draws = np.frombuffer(buf, dtype="<f8", offset=32768)
    cdf = np.cumsum(abs(y) ** 2)
    assert np.array_equal(shots, np.searchsorted(cdf, draws * cdf[-1], side="right"))
    return y, rank, worst


def run(exe, path):
    checks = csv.writer(sys.stderr, lineterminator="\n")
    checks.writerow(["width", "family", "seed", "rank", "gates", "states", "max_error"])
    fixtures = {}
    for w, kind, seed in product((8, 12, 18), FAMILIES, (311, 312, 313)):
        gates = circuit(w, kind, seed)
        v, rank, err = verify(exe, path, w, gates)
        checks.writerow(
            [w, kind, seed, rank, len(gates), len(gates) if w < 18 else 1, err]
        )
        if w < 18:
            continue
        rng = np.random.default_rng(seed + 1000)
        prob = abs(v) ** 2
        addr = np.r_[
            rng.choice(len(v), 128, p=prob / prob.sum()), rng.integers(len(v), size=128)
        ]
        fixtures[kind, seed] = (gates, addr, v[addr])
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "family",
            "seed",
            "rep",
            "mode",
            "method",
            "seconds",
            "peak_MiB",
            "error",
        ]
    )
    jobs = list(product(fixtures, range(3), ("auto", "sector")))
    random.Random(311).shuffle(jobs)
    for (kind, seed), rep, mode in jobs:
        gates, addr, v = fixtures[kind, seed]
        save(path, 18, gates, addr)
        text, data = subprocess.check_output([exe, path, mode]).split(b"\n", 1)
        y = np.frombuffer(data, dtype="<c16")
        assert y.shape == v.shape
        err = np.max(abs(y - v))
        if mode == "sector":
            assert err < 1e-12
        out.writerow([18, kind, seed, rep, mode, *text.decode().split(","), err])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(sys.argv[1], Path(tmp) / "circuit")
