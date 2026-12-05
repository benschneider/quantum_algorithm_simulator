"""Paired timing, admission and independent checks of the depth-four solver."""

import csv
import os
from collections import Counter
from pathlib import Path
import subprocess
import sys
import tempfile

from planner_sweep import native
from network_sweep import HERE, cones, dense, graph, np, points, run


def survey(worker, tmp, n, edges, p, after):
    (tmp / "edges").write_text(str(n) + "\n" + "\n".join(f"{a} {b}" for a, b in edges))
    (tmp / "points").write_text("0 " * (2 * p))
    text = subprocess.check_output(
        [worker, tmp / "edges", tmp / "points", "detail" if after else "survey"],
        text=True,
    )
    rows = [tuple(map(int, r.split())) for r in text.splitlines()]
    if not after:
        rows = [(int(scope >= 0), count, n, scope, b) for count, n, scope, b in rows]
    assert sum(count for _, count, *_ in rows) == len(edges)
    return [
        len(rows),
        sum(count for k, count, *_ in rows if not k),
        sum(row[0] == 2 for row in rows),
        sum(row[0] == 4 for row in rows),
        max(r[-2] for r in rows),
        max(r[-1] for r in rows),
    ]


def reference(tmp, folder, n, p, seed, b, keys):
    path = folder / f"{n}-{p}-{seed}-{b}.csv"
    if not path.exists():
        local = tmp / "torch.csv"
        with local.open("w") as stream:
            subprocess.run(
                [
                    sys.executable,
                    HERE / "torch_reference.py",
                    *map(str, (n, p, seed, b)),
                ],
                check=True,
                stdout=stream,
            )
        path.write_bytes(local.read_bytes())
    data = np.loadtxt(path, skiprows=1, delimiter=",")
    metadata = [(i, c, k[0]) for i, (k, c) in enumerate(keys.items())]
    assert np.array_equal(data[:, :3], metadata) and np.isfinite(data).all()
    return data[:, 3:]


def main(tmp, dest, before, after):
    os.environ["RAYON_NUM_THREADS"] = "1"
    refs = dest / "references"
    refs.mkdir(parents=True, exist_ok=True)
    scans, checks, times = [], [], []

    def save():
        for name, header, rows in [
            (
                "admission",
                "n depth seed build classes declined_edges two_assignments four_assignments max_scope max_arena",
                scans,
            ),
            (
                "checks",
                "n depth seed binding classes local_cut_delta local_gradient_delta total_cut_delta total_gradient_delta cut gradients",
                checks,
            ),
            (
                "trials",
                "n depth seed build trial bindings classes scope arena_bytes extract_ms compile_ms first_ms reused_ms wall_ms peak_MiB",
                times,
            ),
        ]:
            with (dest / f"{name}.csv").open("w") as f:
                out = csv.writer(f, lineterminator="\n")
                out.writerow(header.split())
                out.writerows(rows)

    builds = [("before", before), ("after", after)]
    for seed in (53, 197, 701, 997, 1209, 1210):
        for name, w in builds:
            scans.append(
                [
                    128,
                    4,
                    seed,
                    name,
                    *survey(w, tmp, 128, graph(128, True, seed), 4, name == "after"),
                ]
            )
    for n, p, seed in [
        (10, 4, 311),
        (4096, 2, 311),
        (4096, 3, 311),
        (4096, 4, 311),
        (128, 4, 311),
        (128, 4, 809),
    ]:
        edges = graph(n, True, seed)
        keys = Counter(cones(n, edges, p))
        fit = []
        for name, w in builds:
            stats = survey(w, tmp, n, edges, p, name == "after")
            scans.append([n, p, seed, name, *stats])
            if stats[1] == 0:
                fit.append((name, w))
        assert fit[-1][0] == "after"
        pts = points(p)[: 2 if seed == 311 else 1]
        expected = []
        for b, pt in enumerate(pts):
            local, vals, _ = native(after, tmp, n, edges, [pt], len(keys), "refine")
            if p == 4:
                ref = reference(tmp, refs, n, p, seed, b, keys)
                total = np.array(list(keys.values())) @ ref
                if n == 10:
                    total = dense(n, [(edges, n)] * p, edges, pt)
                delta = np.abs(local - ref)
                diff = np.abs(vals[0] - total)
                assert delta.max() < 2e-12 and diff.max() < 2e-9
                checks.append(
                    [
                        n,
                        p,
                        seed,
                        b,
                        len(keys),
                        delta[:, 0].max(),
                        delta[:, 1:].max(),
                        diff[0],
                        diff[1:].max(),
                        vals[0, 0],
                        " ".join(map(str, vals[0, 1:])),
                    ]
                )
            expected.append(vals[0])
        for trial in range(3):
            for name, w in fit[:: 1 if trial % 2 == 0 else -1]:
                for length in range(1, len(pts) + 1):
                    _, vals, s = native(
                        w, tmp, n, edges, pts[:length], len(keys), "refine"
                    )
                    assert np.max(np.abs(vals - expected[:length])) < 2e-9
                    if name == "after":
                        assert vals.tobytes() == np.array(expected[:length]).tobytes()
                    times.append([n, p, seed, name, trial, length, *s])
        save()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as raw:
        tmp = Path(raw)
        if sys.argv[1] == "build":
            dest = Path(sys.argv[2])
            dest.mkdir(exist_ok=True, parents=True)
            run.build(dest, HERE / "network_worker.rs")
        else:
            directory, before, after = map(Path, sys.argv[1:])
            main(tmp, directory, before.resolve(), after.resolve())
