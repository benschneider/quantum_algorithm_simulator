"""Matched crossover sweep using a temporary instrumented worker."""

import csv
import os
import random
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

import numpy as np
from compatibility import generate, reference, QuantumState, save
from grouping_boundary import fixtures as boundary


def islands(w, seed, bridge):
    a = w // 2
    left = generate(a, "full-spread-2", seed, 96)
    right = [
        (g, [q + a for q in qs], param)
        for g, qs, param in generate(a, "full-spread-2", seed + 119, 96)
    ]
    gates = left[:a] + right[:a]
    for j, (lhs, rhs) in enumerate(zip(left[a:], right[a:])):
        gates.extend([lhs, rhs])
        if j == 16 and bridge != "islands":
            gates.extend([("CX", [0, a], None)] * (2 if bridge == "cancel" else 1))
    return gates


def design(panel):
    if panel == "screen":
        circuits = product(
            (12, 16), (1201, 1202), (48, 192), ("tail", "spread"), (4, 6)
        )
        ratios = (1, 2, 4, 8, 16)
    elif panel == "final":
        circuits = product(
            (13, 16, 18), (1281, 1282), (80, 224), ("tail", "spread"), (4, 6)
        )
        ratios = (2.125, 3, 4, 6)
    elif panel == "stress":
        circuits = product(
            (14, 16), (1241, 1242), (192,), ("islands", "cancel", "bridge"), (4,)
        )
        ratios = (2, 3, 4, 8)
    else:
        circuits = product(
            (14, 17), (1221, 1222), (96, 288), ("tail", "spread"), (3, 5)
        )
        ratios = (2, 3, 5, 7, 10)
    return circuits, ratios


def fixtures(tmp, panel):
    if panel in ("boundary", "edge", "legacy"):
        seeds = (1261, 1262, 1263) if panel == "edge" else (1141, 1142, 1143)
        if panel == "legacy":
            seeds = (1101, 1102, 1103)
        return {
            (w, s, f, 192, n, n // 8 + delta, order): payload
            for (w, s, f, n, delta, order), payload in boundary(tmp, seeds).items()
        }
    circuits, ratios = design(panel)
    cases = {}
    for w, seed, depth, order, m in circuits:
        family = f"full-{order}-{m}"
        gates = (
            islands(w, seed, order)
            if panel == "stress"
            else generate(w, family, seed, depth)
        )
        state = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(state)
        v = state.get_vector()
        rng = np.random.default_rng(seed + 117)
        keys = rng.permutation(len(v))
        for ratio in ratios:
            n = int(ratio * (1 << (w - m)))
            if n > min(len(keys), 65536):
                continue
            addr = keys[:n]
            key = w, seed, family, depth, n, n, "unique"
            dest = Path(tmp) / "-".join(map(str, key))
            save(dest, w, gates, addr)
            cases[key] = dest, v[addr]
    return cases


def bench(tmp, worker, panel, other=None):
    cases = fixtures(tmp, panel)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "seed",
            "family",
            "depth",
            "batch",
            "distinct",
            "order",
            "visits",
            "costed",
            "paths",
            "shared",
            "varying",
            "rep",
            "policy",
            "route",
            "ms",
            "peak_MiB",
            "error",
        ]
    )

    def invoke(bin, path, policy):
        return subprocess.run(
            [bin, path, "auto"],
            env={**os.environ, "QS_PATH_POLICY": policy},
            capture_output=True,
            check=True,
        )

    traces = {}
    for k, (path, _) in cases.items():
        trace = invoke(worker, path, "trace").stderr.decode().strip().split(",")
        traces[k] = trace[1:] if trace[0] == "trace" else [""] * 5
    modes = ["skip", "force"] if not other else ["old", "new"]
    jobs = list(product(cases, modes, range(3)))
    random.Random(85).shuffle(jobs)
    for key, policy, rep in jobs:
        path, v = cases[key]
        bin = worker if not other else other[policy == "new"]
        line, body = invoke(bin, path, policy).stdout.split(b"\n", 1)
        route, t, rss = line.decode().split(",")
        if policy == "force":
            assert (route == "ConstrainedPaths") == bool(traces[key][0])
        values = np.frombuffer(body, dtype="<c16")
        assert values.shape == v.shape
        err = np.max(abs(values - v))
        assert err < (1e-12 if route == "ConstrainedPaths" else 1e-6)
        out.writerow(
            [*key, *traces[key], rep, policy, route, float(t) * 1000, rss, err]
        )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        bench(tmp, *sys.argv[1:3], sys.argv[3:])
