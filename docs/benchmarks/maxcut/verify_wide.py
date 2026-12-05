"""Direct per-template comparison of the refined worker with spatial MPS."""

import csv
from collections import Counter
import os
from pathlib import Path
import sys
import tempfile
from network_sweep import ANGLES, HERE, cones, graph, np, references, run
from planner_sweep import native


def main(tmp, worker, spatial, cached=None):
    os.environ["RAYON_NUM_THREADS"] = "1"
    n, p = 4096, 3
    edges = graph(n, True)
    counts = Counter(cones(n, edges, p))
    if cached:
        ref = np.loadtxt(cached, skiprows=1)
    else:
        ref, _, _ = references(tmp, spatial, counts, p)
    local, vals, _ = native(worker, tmp, n, edges, [ANGLES[:6]], len(counts), "refine")
    total = np.array(list(counts.values())) @ ref
    assert local.shape == ref.shape and np.max(np.abs(local - ref)) < 2e-12
    assert np.max(np.abs(vals[0] - total)) < 2e-9
    out = csv.writer(sys.stdout, lineterminator="\n")
    names = ["cut", "gamma1", "beta1", "gamma2", "beta2", "gamma3", "beta3"]
    out.writerow(["template", "edges", "wires"] + names + [f"mps_{k}" for k in names])
    for i, ((key, count), x, y) in enumerate(
        zip(counts.items(), local, ref, strict=True)
    ):
        out.writerow([i, count, key[0], *x, *y])
    out.writerow(["total", len(edges), n, *vals[0], *total])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as raw:
        tmp = Path(raw)
        if len(sys.argv) == 3:
            main(tmp, sys.argv[1], None, sys.argv[2])
        else:
            (tmp / "ref").mkdir()
            main(
                tmp,
                run.build(tmp, HERE / "network_worker.rs"),
                run.build(tmp / "ref", HERE / "worker.rs", ("num_complex", "nalgebra")),
            )
