"""Compare admission at depths four and five and time recovered graphs."""

import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from workspace_sweep import graph, trials


def detail(tmp, worker):
    text = subprocess.check_output(
        [worker, tmp / "edges", tmp / "points", "detail"], text=True
    )
    return [list(map(int, row.split())) for row in text.splitlines()]


def admission(tmp, old, new, wide=False):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n depth seed classes declined_edges_before declined_edges_after unchanged_classes recovered_classes largest_recovered_arena_bytes".split()
    )
    seeds = (53, 197, 311, 701, 809, 997, 1209, 1210, 1223, 1237, 1259)
    cases = [(128, 4, k) for k in seeds] + [(4096, 5, 311)]
    if wide:
        cases = [(4096, 5, k) for k in (311, 809, 1259)] + [(8192, 5, 311)]
    for n, p, seed in cases:
        (tmp / "points").write_text("0 " * (2 * p))
        edges = graph(n, True, seed)
        (tmp / "edges").write_text(f"{n}\n" + "\n".join(f"{a} {b}" for a, b in edges))
        prev, now = detail(tmp, old), detail(tmp, new)
        assert sum(x[1] for x in prev) == len(edges)
        recovered = []
        for x, y in zip(prev, now, strict=True):
            assert x[1:3] == y[1:3]
            if x[0]:
                assert x == y
            elif y[0]:
                recovered.append(y[-1])
        out.writerow(
            [
                n,
                p,
                seed,
                len(prev),
                sum(x[1] for x in prev if not x[0]),
                sum(x[1] for x in now if not x[0]),
                sum(bool(x[0]) for x in prev),
                len(recovered),
                max(recovered, default=0),
            ]
        )


if __name__ == "__main__":
    os.environ.update(MAXCUT_ORDER="bfs", RAYON_NUM_THREADS="1")
    mode, *workers = sys.argv[1:]
    with tempfile.TemporaryDirectory() as tmp:
        if mode in ("admission", "wide"):
            admission(Path(tmp), *workers, wide=mode == "wide")
        elif mode == "recovered":
            (new,) = workers
            trials(
                Path(tmp),
                {"after": new},
                products=True,
                cases=[(128, 4, 1209), (128, 4, 1259)],
            )
        else:
            raise ValueError(mode)
