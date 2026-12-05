"""Exact local MaxCut contributions on cycles and cycles plus a perfect matching."""

import csv
from collections import Counter
import os
from pathlib import Path
import random
import sys
import tempfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "repeated-gradients"))
from deep_chain_bench import bench, run  # noqa: E402

ANGLES = (0.43, 0.27, -0.61, 0.19, 0.72, -0.23, 0.39, 0.37)


def graph(n, cubic, seed=311):
    edges = {tuple(sorted((i, (i + 1) % n))) for i in range(n)}
    if cubic:
        rng = random.Random(seed)
        ids = list(range(n))
        while True:
            rng.shuffle(ids)
            extra = {tuple(sorted(e)) for e in zip(ids[::2], ids[1::2])}
            if not edges.intersection(extra):
                edges.update(extra)
                break
    assert len(edges) == n * (3 if cubic else 2) // 2
    return sorted(edges)


def cones(n, edges, p):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    for a, b in edges:
        ids = {a: 0, b: 1}
        layers = []
        for _ in range(p):
            size = len(ids)
            pairs = set()
            for u in list(ids):
                for v in adj[u]:
                    j = ids.setdefault(v, len(ids))
                    pairs.add(tuple(sorted((ids[u], j))))
            layers.append((tuple(sorted(pairs)), size))
        yield len(ids), tuple(reversed(layers))


def encode(key):
    n, layers = key
    rank = list(range(n))
    order = os.environ.get("MAXCUT_ORDER", "dfs")
    assert order in ("dfs", "bfs")
    if order == "dfs":
        # Split the discovery forest at the measured edge. Place each subtree
        # contiguously and the two measured endpoints next to each other.
        children = [[] for _ in range(n)]
        edges = layers[0][0]
        for j in range(2, n):
            parent = min(a for a, b in edges if b == j)
            children[parent].append(j)

        def visit(i):
            yield i
            for c in children[i]:
                yield from visit(c)

        traversal = list(visit(0))[::-1] + list(visit(1))
        for i, j in enumerate(traversal):
            rank[j] = i
    assert rank[1] == rank[0] + 1
    row = [n, rank[0]]
    for edges, size in layers:
        row.append(len(edges))
        for a, b in edges:
            row.extend(sorted((rank[a], rank[b])))
        row.append(size)
        row.extend(rank[:size])
    return " ".join(map(str, row))


def dense(n, layers, observed, angles):
    """Independent state and forward tangents, directly applying cost phases and X mixers."""
    x = np.arange(1 << n)

    def cost(edges):
        return sum(((x >> i) ^ (x >> j)) & 1 for i, j in edges)

    z = np.zeros((1 + len(angles), len(x)), dtype=complex)
    z[0, :] = 2.0 ** (-n / 2)
    for layer, (edges, size) in enumerate(layers):
        gamma, beta = angles[2 * layer : 2 * layer + 2]
        c = cost(edges)
        z *= np.exp(-1j * gamma * c)
        z[1 + 2 * layer] -= 1j * c * z[0]
        for i in range(size):
            flip = x ^ (1 << i)
            z = np.cos(beta) * z - 1j * np.sin(beta) * z[:, flip]
            z[2 + 2 * layer] -= 1j * z[0, flip]
    values = (z.conj() * (z[0] * cost(observed))).real.sum(axis=1)
    values[1:] *= 2
    return values


def measure(worker, file, n, edges, p, shared):
    start = time.perf_counter()
    counts = Counter()
    keys = []
    for key in cones(n, edges, p):
        counts[key] += 1
        if not shared:
            keys.append(key)
    width = max(k[0] for k in counts)
    if width > 14:
        return [width, len(counts), "width-limit"], None
    if shared:
        keys = list(counts)
    file.write_text("\n".join(map(encode, keys)))
    plan = time.perf_counter() - start
    ns, peak, rows = bench.measure([worker, file, *map(str, ANGLES[: 2 * p])])
    total = np.zeros(1 + 2 * p)
    result = {}
    for key, row in zip(keys, rows, strict=True):
        assert len(row) == len(total) and np.isfinite(row).all()
        assert row == result.setdefault(key, row)
        total += np.array(row) * (counts[key] if shared else 1)
    ms = 1000 * (time.perf_counter() - start)
    return [width, len(counts), "ok", plan * 1000, ns / 1e6, ms, peak], (total, result)


def main(tmp, worker):
    os.environ["RAYON_NUM_THREADS"] = "1"
    out = csv.writer(sys.stdout, lineterminator="\n")
    header = "graph n edges depth shared trial width classes status plan_ms native_ms wall_ms worker_MiB local_error full_error cut gradients".split()
    out.writerow(header)
    cache = {}
    for cubic in (False, True):
        for n in (10, 128, 4096):
            edges = graph(n, cubic)
            for p in (1, 2, 3) if cubic else (2, 4):
                angles = ANGLES[: 2 * p]
                full = dense(n, [(edges, n)] * p, edges, angles) if n == 10 else None
                refs = None
                for trial in range(3):
                    modes = [True, False] if n == 128 and p == 2 else [True]
                    for shared in modes if trial % 2 == 0 else modes[::-1]:
                        stats, data = measure(
                            worker, tmp / "input", n, edges, p, shared
                        )
                        r = [
                            "cubic" if cubic else "cycle",
                            n,
                            len(edges),
                            p,
                            shared,
                            trial,
                            *stats,
                        ]
                        if data is not None:
                            total, results = data
                            if refs is None:
                                refs = results
                            assert refs == results
                            error = 0.0
                            for key, v in results.items():
                                if key not in cache:
                                    cache[key] = dense(*key, [(0, 1)], angles)
                                error = max(error, np.max(np.abs(cache[key] - v)))
                            assert error < 2e-11, error
                            delta = "" if full is None else np.max(np.abs(full - total))
                            assert full is None or delta < 2e-10, delta
                            r.extend(
                                [error, delta, total[0], " ".join(map(str, total[1:]))]
                            )
                        out.writerow(r + [""] * (len(header) - len(r)))
                        sys.stdout.flush()
                    if data is None:
                        break


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        worker = (
            sys.argv[1]
            if len(sys.argv) > 1
            else run.build(tmp, HERE / "worker.rs", ("num_complex", "nalgebra"))
        )
        main(tmp, worker)
