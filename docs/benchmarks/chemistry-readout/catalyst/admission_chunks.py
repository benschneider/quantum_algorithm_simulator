"""Compare one batch with four calls for the same addresses in one worker."""

import csv
import random
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np
from frontier_oracle import general
from separator_wide import save


def run(worker, tmp):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "shape",
            "seed",
            "mode",
            "rep",
            "ms",
            "peak_MiB",
            "max_abs",
            "rel_l2",
            "max_rel",
        ]
    )
    fixtures = {}
    for panel in ["confirm", "limits"]:
        with open(f"admission_{panel}.csv") as f:
            rows = list(csv.DictReader(f))

        def key(r):
            return int(r["width"]), r["shape"], int(r["seed"])

        def declines(v):
            return {
                key(r)
                for r in rows
                if r["version"] == v
                and r["route"] == "declined"
                and int(r["batch"]) == 65536
            }

        for w, shape, s in sorted(declines("old") - declines("new")):
            gates, a, v = general(w, 8, shape, s, 65536)
            p = Path(tmp) / f"{w}-{shape}-{s}"
            save(p, w, gates, a)
            fixtures[w, shape, s] = p, v
    jobs = [
        (k, mode, rep)
        for k in fixtures
        for mode in ["auto", "chunked"]
        for rep in range(7)
    ]
    random.Random(475).shuffle(jobs)
    for k, mode, rep in jobs:
        p, v = fixtures[k]
        header, data = subprocess.check_output([worker, p, mode], timeout=20).split(
            b"\n", 1
        )
        route, t, rss = header.decode().split(",")
        assert route == ("PartialPaths" if mode == "auto" else "Chunked")
        x = np.frombuffer(data, dtype="<c16")
        assert x.shape == v.shape
        e = abs(x - v)
        errors = (
            np.max(e),
            np.linalg.norm(e) / np.linalg.norm(v),
            np.max(e[v != 0] / abs(v[v != 0])),
        )
        assert all(a < b for a, b in zip(errors, [1e-13, 1e-12, 1e-8]))
        out.writerow([*k, mode, rep, float(t) * 1000, rss, *errors])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(sys.argv[1], tmp)
