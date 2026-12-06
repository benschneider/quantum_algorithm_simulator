"""Interleaved baseline and candidate binaries on fresh terminal-phase fixtures."""

import csv
import random
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path
import numpy as np
from circuit_sector import circuit, save, reference, QuantumState


def run(
    old,
    new,
    tmp,
    widths=(12, 16, 20),
    seeds=(921, 922),
    families=("full", "medium", "mixed"),
    generate=circuit,
    counts=None,
    baseline="auto",
):
    fixtures = {}
    for w, seed, f in product(widths, seeds, families):
        gates = generate(w, f, seed, depth=192)
        state = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(state)
        v = state.get_vector()
        p = abs(v) ** 2
        rng = np.random.default_rng(seed + 311)
        for n in counts or (256, min(1 << w, 65536)):
            if n == 1 << w:
                addr = np.arange(n)
            else:
                addr = np.r_[
                    rng.choice(len(v), (n + 1) // 2, p=p / p.sum()),
                    rng.integers(len(v), size=n // 2),
                ]
            path = Path(tmp) / f"{w}-{seed}-{f}-{n}"
            save(path, w, gates, addr)
            fixtures[w, seed, f, n] = path, v[addr]
    measure(old, new, fixtures, baseline)


def measure(old, new, fixtures, baseline="auto", extra=(), reps=3):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "seed",
            "family",
            "batch",
            *extra,
            "rep",
            "version",
            "route",
            "ms",
            "peak_MiB",
            "max_error",
        ]
    )
    jobs = list(product(fixtures, range(reps), ("old", "new")))
    random.Random(921).shuffle(jobs)
    for key, rep, version in jobs:
        path, v = fixtures[key]
        line, buf = subprocess.check_output(
            [
                old if version == "old" else new,
                path,
                baseline if version == "old" else "auto",
            ]
        ).split(b"\n", 1)
        route, sec, rss = line.decode().split(",")
        values = np.frombuffer(buf, dtype="<c16")
        assert v.shape == values.shape
        err = np.max(abs(v - values))
        assert err < (
            1e-12
            if route in ("TerminalMonomial", "ConstrainedPaths", "FactoredPaths", "PartialPaths")
            else 1e-6
        )
        out.writerow([*key, rep, version, route, float(sec) * 1000, rss, err])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(*sys.argv[1:], tmp)
