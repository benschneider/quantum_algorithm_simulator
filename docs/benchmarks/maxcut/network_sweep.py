"""Replay a bounded space-time contraction against dense and spatial MPS."""

from collections import Counter
import csv
import hashlib
import math
import os
from pathlib import Path
import random
import statistics
import sys
import tempfile
import time
import numpy as np
from sweep import ANGLES, HERE, bench, cones, dense, encode, graph, run


def points(p):
    return [ANGLES[: 2 * p]] + [
        tuple(a + 0.05 * math.sin(3 * j + i) for i, a in enumerate(ANGLES[: 2 * p]))
        for j in range(1, 9)
    ]


def prepare(n, edges, p, file):
    counts = Counter(cones(n, edges, p))
    file.write_text("\n".join(f"{v} {encode(k)}" for k, v in counts.items()))
    return counts


def measure(worker, tmp, n, edges, p, bindings):
    start = time.perf_counter()
    counts = prepare(n, edges, p, tmp / "graph")
    (tmp / "points").write_text("\n".join(" ".join(map(str, v)) for v in bindings))
    extract = 1000 * (time.perf_counter() - start)
    _, rss, rows = bench.measure([worker, tmp / "graph", tmp / "points"])
    ms = 1000 * (time.perf_counter() - start)
    plan, scope, arena = rows[0]
    data = np.array(rows[2 : 2 + len(counts)])
    vals = np.array([rows[1], *rows[2 + len(counts) :]])
    assert vals.shape == (len(bindings), 2 * p + 2) and data.shape == (
        len(counts),
        1 + 2 * p,
    )
    assert np.isfinite(vals).all() and np.isfinite(data).all()
    times = [
        extract,
        plan / 1e6,
        vals[0, 0] / 1e6,
        statistics.mean(vals[1:, 0]) / 1e6 if len(bindings) > 1 else "",
        ms,
        rss,
    ]
    return counts, data, vals[:, 1:], [int(scope), int(arena), *times]


def references(tmp, worker, counts, p):
    os.environ["MAXCUT_ORDER"] = "dfs"
    text = "\n".join(map(encode, counts))
    os.environ["MAXCUT_ORDER"] = "bfs"
    path = tmp / "refinput"
    path.write_text(text)
    ns, peak, data = bench.measure([worker, path, *map(str, ANGLES[: 2 * p])])
    return np.array(data), ns / 1e6, peak


def cases():
    for n in (10, 128, 4096):
        for p in (2, 3):
            yield "cubic", n, graph(n, True), p
    yield "cycle", 4096, graph(4096, False), 4
    rng = random.Random(701)
    yield "irregular", 128, [e for e in graph(128, True) if rng.random() < 0.73], 3


def main(tmp, worker, ref):
    os.environ.update(RAYON_NUM_THREADS="1", MAXCUT_ORDER="bfs")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "graph n edges depth classes width bindings trial scope arena_bytes extract_ms compile_ms first_ms reused_ms wall_ms worker_MiB check local_delta total_delta ref_native_ms ref_MiB first_cut first_gradient all_sha256".split()
    )
    for family, n, edges, p in cases():
        pts = points(p)
        counts = Counter(cones(n, edges, p))
        width = max(k[0] for k in counts)
        expected = None
        totals = None
        ref_ms = ref_peak = ""
        if width <= 14:
            checks = np.array([dense(*k, [(0, 1)], pts[0]) for k in counts])
            method = "dense-local"
        else:
            checks, ref_ms, ref_peak = references(tmp, ref, counts, p)
            method = "spatial-mps"
        assert np.isfinite(checks).all()
        expected = np.array(list(counts.values())) @ checks
        if n == 10:
            method = "dense-full-and-local"
            totals = np.array([dense(n, [(edges, n)] * p, edges, x) for x in pts])
        saved = {}
        for trial in range(3):
            for bindings in (pts[:1], pts):
                ks, local, vals, s = measure(worker, tmp, n, edges, p, bindings)
                assert ks == counts
                delta = np.max(np.abs(local - checks))
                total = (
                    np.max(np.abs(vals[0] - expected))
                    if totals is None
                    else np.max(np.abs(vals - totals[: len(bindings)]))
                )
                assert delta < 2e-11 and total < 2e-9, (family, n, p, delta, total)
                for v, pt in zip(vals, bindings, strict=True):
                    assert saved.setdefault(pt, v.tobytes()) == v.tobytes()
                out.writerow(
                    [
                        family,
                        n,
                        len(edges),
                        p,
                        len(counts),
                        width,
                        len(bindings),
                        trial,
                        *s,
                        method,
                        delta,
                        total,
                        ref_ms,
                        ref_peak,
                        vals[0, 0],
                        " ".join(map(str, vals[0, 1:])),
                        hashlib.sha256(vals.astype("<f8").tobytes()).hexdigest(),
                    ]
                )
                sys.stdout.flush()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as raw:
        tmp = Path(raw)
        if len(sys.argv) == 3:
            worker, ref = sys.argv[1:]
        else:
            (tmp / "ref").mkdir()
            worker = run.build(tmp, HERE / "network_worker.rs")
            ref = run.build(
                tmp / "ref", HERE / "worker.rs", ("num_complex", "nalgebra")
            )
        main(tmp, worker, ref)
