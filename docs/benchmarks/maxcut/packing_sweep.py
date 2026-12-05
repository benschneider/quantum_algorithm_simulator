"""Paired timing of parity batch scheduling, verifying the saved numerical digests."""

from collections import Counter
import csv
import os
from pathlib import Path
import sys
import tempfile

from five_sweep import POINTS
from network_sweep import HERE, graph, points, cones
from planner_sweep import native
from workspace_sweep import digest


def trials(before, after, tmp, mode=None):
    previous = {}
    for file in ("five/controls.csv", "allowance/trials.csv"):
        with (HERE / file).open() as f:
            for row in csv.DictReader(f):
                key = (
                    int(row.get("n", 4096)),
                    int(row.get("depth", 5)),
                    int(row["seed"]),
                    int(row["first_binding"]),
                )
                previous[key] = row["sha256"]
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n depth seed trial first_binding workers budget_MiB method classes scope max_plan_bytes extract_ms compile_ms first_ms next_ms wall_ms peak_MiB batch_bytes lanes sha256".split()
    )
    os.environ["MAXCUT_ORDER"] = "bfs"
    cases = [
        (4096, 5, 1259),
        (4096, 5, 809),
        (4096, 5, 311),
        (128, 4, 311),
        (4096, 4, 311),
    ]
    if mode == "held-out":
        cases = [(128, 4, 809), (4096, 2, 311)]
    if mode == "validation":
        cases = [(128, 4, 1209), (128, 4, 1259)]
    for n, p, seed in cases:
        edges = graph(n, True, seed)
        k = len(Counter(cones(n, edges, p)))
        pts = POINTS if p == 5 else points(p)[:2]
        os.environ["PARITY_VISITS"] = str(
            (1 << 28) if seed == 1259 else (1 << 25) if seed == 809 else (1 << 24)
        )
        modes = [(8, 32), (8, 128)]
        if p == 5 and seed == 1259:
            modes.append((4, 32))
        if mode == "held-out":
            modes = [(2, 32), (4, 48), (8, 48), (8, 96)] if n == 128 else [(8, 32)]
        if mode == "validation":
            from workspace_sweep import refs, np

            reference = refs(n, p, seed, Counter(cones(n, edges, p)))
            os.environ["PARITY_VISITS"] = str(1 << 24)
            modes = [(8, 32), (8, 64), (8, 96)]
        for trial in (-1, 0, 1, 2):
            b = int(trial < 0)
            for w, mib in modes[trial:] + modes[:trial]:
                os.environ["RAYON_NUM_THREADS"] = str(w)
                os.environ["PARITY_BATCH"] = f"{w},{mib}"
                builds = [("before", before), ("after", after)]
                if trial % 2:
                    builds.reverse()
                for method, exe in builds:
                    local, vals, stats = native(
                        exe, tmp, n, edges, pts[::-1] if b else pts, k, "refine"
                    )
                    got = digest(local, vals)
                    if mode == "validation":
                        assert np.max(abs(local - reference[b][0])) < 2e-12
                        assert (
                            np.max(
                                abs(
                                    vals
                                    - np.array([reference[b][1], reference[1 - b][1]])
                                )
                            )
                            < 2e-10
                        )
                        previous.setdefault((n, p, seed, b), got)
                    assert got == previous[n, p, seed, b]
                    assert stats[2] <= stats[-2] <= mib << 20 and stats[-1] <= w
                    out.writerow([n, p, seed, trial, b, w, mib, method, *stats, got])
                    sys.stdout.flush()


if __name__ == "__main__":
    mode = sys.argv[3] if len(sys.argv) > 3 else None
    assert mode in (None, "validation", "held-out")
    with tempfile.TemporaryDirectory() as tmp:
        trials(Path(sys.argv[1]), Path(sys.argv[2]), Path(tmp), mode)
