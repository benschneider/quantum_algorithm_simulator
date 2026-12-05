"""Benchmark independent parity circuits with a shared numerical memory limit."""

import csv
import os
from pathlib import Path
import sys
import tempfile

from five_sweep import POINTS, extract
from network_sweep import HERE, graph, run, points, cones
from planner_sweep import native
from workspace_sweep import digest, Counter


def trials(tmp, worker, baseline=None):
    modes = [
        (0, 32),
        (1, 32),
        (2, 32),
        (4, 32),
        (8, 32),
        (2, 64),
        (4, 64),
        (8, 64),
        (4, 128),
        (8, 128),
        (8, 256),
    ]
    if baseline:
        modes = [(0, 32), (8, 32), (8, 64), (8, 128), (8, 256)]
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n depth seed trial first_binding workers limit_MiB classes scope max_plan_bytes extract_ms compile_ms first_ms next_ms wall_ms worker_MiB batch_bytes max_lanes sha256".split()
        + (["build"] if baseline else [])
    )
    for n, p in [(4096, 5), (128, 4), (4096, 4)]:
        if p == 5:
            edges, keys, *_ = extract(worker, tmp)
            pts = POINTS
            selected = modes
            file = "trials"
        else:
            edges = graph(n, True, 311)
            keys = Counter(cones(n, edges, p))
            pts = points(p)[:2]
            selected = [(0, 32), (8, 32), (8, 128)]
            file = "controls"
        with (HERE / "five" / f"{file}.csv").open() as f:
            old = {
                int(row["first_binding"]): row["sha256"]
                for row in csv.DictReader(f)
                if p == 5
                or (int(row["n"]), int(row["depth"]), int(row["seed"])) == (n, p, 311)
            }
        for trial in (-1, 0, 1, 2):
            b = int(trial < 0)
            seq = selected[trial:] + selected[:trial]
            if trial % 2:
                seq = seq[::-1]
            builds = [("after", worker)]
            if baseline:
                builds.append(("before", baseline))
                if trial % 2:
                    builds.reverse()
            for (threads, mib), (name, exe) in (
                (s, bld) for s in seq for bld in builds
            ):
                os.environ["RAYON_NUM_THREADS"] = str(max(threads, 1))
                if threads:
                    os.environ["PARITY_BATCH"] = f"{threads},{mib}"
                else:
                    os.environ.pop("PARITY_BATCH", None)
                local, vals, s = native(
                    exe, tmp, n, edges, pts[::-1] if b else pts, len(keys), "refine"
                )
                if not threads:
                    s.extend([s[2], 1])
                assert s[2] <= s[-2] <= mib << 20 and s[-1] <= max(threads, 1)
                assert local.shape == (len(keys), 2 * p + 1) and vals.shape == (
                    2,
                    2 * p + 1,
                )
                h = digest(local, vals)
                assert h == old[b]
                out.writerow(
                    [n, p, 311, trial, b, threads, mib, *s, h]
                    + ([name] if baseline else [])
                )
                sys.stdout.flush()


if __name__ == "__main__":
    mode, target, *rest = sys.argv[1:]
    os.environ.update(MAXCUT_ORDER="bfs", PARITY_BUFFERS="shared")
    if mode == "build":
        d = Path(target)
        d.mkdir(exist_ok=True, parents=True)
        run.build(
            d,
            HERE / "network_worker.rs",
            extra_crates=("rayon",),
            rustc_args=["--cfg", "batch"],
        )
    elif mode == "compare":
        (candidate,) = rest
        with tempfile.TemporaryDirectory() as tmp:
            trials(Path(tmp), Path(candidate), Path(target))
    elif mode == "trials":
        with tempfile.TemporaryDirectory() as tmp:
            trials(Path(tmp), Path(target))
    else:
        raise ValueError(mode)
