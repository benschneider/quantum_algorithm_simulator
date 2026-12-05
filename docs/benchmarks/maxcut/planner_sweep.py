"""Pair Python and native extraction on identical graph inputs and bindings."""

import csv
import hashlib
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

from network_sweep import HERE, bench, cases, measure, np, points, prepare, run


def native(worker, tmp, n, edges, pts, k, side):
    start = time.perf_counter()
    (tmp / "edges").write_text(str(n) + "\n" + "\n".join(f"{a} {b}" for a, b in edges))
    (tmp / "points").write_text("\n".join(" ".join(map(str, x)) for x in pts))
    _, peak, rows = bench.measure([worker, tmp / "edges", tmp / "points", side])
    wall = 1000 * (time.perf_counter() - start)
    plan, scope, arena, ext, *extra = rows[0]
    vals = np.array([rows[1], *rows[k + 2 :]])
    stats = [
        int(extra[0]) if extra else k,
        int(scope),
        int(arena),
        ext / 1e6,
        (plan - ext) / 1e6,
        vals[0, 0] / 1e6,
        statistics.mean(vals[1:, 0]) / 1e6 if len(pts) > 1 else "",
        wall,
        peak,
        *map(int, extra[1:]),
    ]
    return np.array(rows[2 : k + 2]), vals[:, 1:], stats


def main(tmp, worker):
    os.environ.update(RAYON_NUM_THREADS="1", MAXCUT_ORDER="bfs")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "graph n edges depth classes bindings trial planner evaluated local_delta total_delta scope arena_bytes extract_ms compile_ms first_ms reused_ms wall_ms worker_MiB all_sha256".split()
    )
    for family, n, edges, p in cases():
        keys = prepare(n, edges, p, tmp / "expected")
        for pts in (points(p)[:1], points(p)):
            expected = None
            for trial in range(3):
                for side in (
                    ("native", "python", "refine")
                    if trial % 2 == 0
                    else ("refine", "python", "native")
                ):
                    if side != "python":
                        local, vals, s = native(
                            worker, tmp, n, edges, pts, len(keys), side
                        )
                    else:
                        _, local, vals, s = measure(worker, tmp, n, edges, p, pts)
                        s.insert(0, len(keys))
                    data = local, vals
                    if expected is None:
                        expected = data
                    deltas = [np.max(np.abs(x - y)) for x, y in zip(data, expected)]
                    assert deltas[0] < 2e-12 and deltas[1] < 2e-9
                    if side != "refine":
                        assert all(
                            x.tobytes() == y.tobytes() for x, y in zip(data, expected)
                        )
                    out.writerow(
                        [
                            family,
                            n,
                            len(edges),
                            p,
                            len(keys),
                            len(pts),
                            trial,
                            side,
                            s[0],
                            *deltas,
                            *s[1:],
                            hashlib.sha256(vals.astype("<f8").tobytes()).hexdigest(),
                        ]
                    )
                    sys.stdout.flush()
        keys = subprocess.check_output(
            [worker, tmp / "edges", tmp / "points", "keys"], text=True
        )
        assert keys.rstrip() == (tmp / "expected").read_text()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as raw:
        tmp = Path(raw)
        main(
            tmp,
            sys.argv[1]
            if len(sys.argv) > 1
            else run.build(tmp, HERE / "network_worker.rs"),
        )
