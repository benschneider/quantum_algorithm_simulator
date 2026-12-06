"""Compare public query routes near full rank on fresh seeds and widths."""

import csv
import random
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

import numpy as np
from circuit_sector import QuantumState, circuit, reference, save


def run(exe, path):
    fixtures = {}
    for w, deficit, seed in product((16, 18, 20), (0, 1, 2, 4), (901, 902, 903)):
        gates = circuit(w, "full", seed, initial=w - deficit, depth=192)
        q = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(q)
        v = q.get_vector()
        prob = abs(v) ** 2
        rng = np.random.default_rng(seed + 1000)
        addr = np.r_[
            rng.choice(len(v), 128, p=prob / prob.sum()), rng.integers(len(v), size=128)
        ]
        fixtures[w, deficit, seed] = (gates, addr, v[addr])
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "deficit",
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
    random.Random(901).shuffle(jobs)
    for (w, d, s), rep, m in jobs:
        gates, addr, v = fixtures[w, d, s]
        save(path, w, gates, addr)
        line, buf = subprocess.check_output([exe, path, m]).split(b"\n", 1)
        y = np.frombuffer(buf, dtype="<c16")
        assert y.shape == v.shape
        err = np.max(abs(y - v))
        assert err < (1e-12 if m == "sector" else 1e-6)
        fields = line.decode().split(",")
        if m == "sector":
            assert fields[0] == f"rank{w - d}"
        out.writerow([w, d, s, rep, m, *fields, err])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(sys.argv[1], Path(tmp) / "circuit")
