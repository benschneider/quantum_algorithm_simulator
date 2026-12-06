"""Matched query-count sweep for terminal phases."""

import csv
import random
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

import numpy as np
from circuit_sector import circuit, save, reference, FAMILIES, QuantumState


def run(worker, tmp, methods, seeds):
    sizes = (1, 256, 4096, 65536)
    records = {}
    for family, seed in product(FAMILIES, seeds):
        gates = circuit(18, family, seed)
        q = QuantumState(18)
        for g in gates:
            reference(g).update_quantum_state(q)
        v = q.get_vector()
        rng = np.random.default_rng(seed + 1000)
        p = abs(v) ** 2
        addr = np.empty(max(sizes), dtype=np.uint64)
        addr[::2] = rng.choice(len(v), len(addr) // 2, p=p / p.sum())
        addr[1::2] = rng.integers(len(v), size=len(addr) // 2)
        for n in sizes:
            path = Path(tmp) / f"{family}-{seed}-{n}"
            save(path, 18, gates, addr[:n])
            records[family, seed, n] = path, v[addr[:n]]
    jobs = list(product(records, range(3), methods))
    random.Random(311).shuffle(jobs)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "family",
            "seed",
            "batch",
            "rep",
            "mode",
            "route",
            "ms",
            "peak_MiB",
            "max_error",
        ]
    )
    for key, rep, mode in jobs:
        path, v = records[key]
        line, buf = subprocess.check_output([worker, path, mode]).split(b"\n", 1)
        route, seconds, peak = line.decode().split(",")
        x = np.frombuffer(buf, dtype="<c16")
        assert x.shape == v.shape
        err = np.max(abs(v - x))
        assert err < 1e-6
        if mode == "sector" or mode == "mono" and key[0] not in ("late", "mixed"):
            assert err < 1e-12
        out.writerow([*key, rep, mode, route, float(seconds) * 1000, peak, err])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(
            sys.argv[1],
            tmp,
            sys.argv[2:] or ["auto", "sector", "mono"],
            (311, 312, 313),
        )
