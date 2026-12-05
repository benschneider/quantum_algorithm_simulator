"""Plan without running or allocating the contraction arenas."""

import csv
from pathlib import Path
import subprocess
import sys
import tempfile
from sweep import HERE, graph, run


def main(tmp, worker):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n depth classes declined_classes declined_edges max_wires max_admitted_scope max_admitted_arena".split()
    )
    for n in (128, 4096):
        edges = graph(n, True)
        path = tmp / "edges"
        path.write_text(str(n) + "\n" + "\n".join(f"{a} {b}" for a, b in edges))
        for p in (2, 3, 4, 5):
            pts = tmp / "points"
            pts.write_text("0 " * (2 * p))
            text = subprocess.check_output([worker, path, pts, "survey"], text=True)
            rows = [tuple(map(int, r.split())) for r in text.splitlines()]
            count, size, scope, arena = zip(*rows)
            assert sum(count) == len(edges)
            out.writerow(
                [
                    n,
                    p,
                    len(rows),
                    scope.count(-1),
                    sum(c for c, s in zip(count, scope) if s == -1),
                    max(size),
                    max(scope),
                    max(arena),
                ]
            )
            sys.stdout.flush()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as raw:
        tmp = Path(raw)
        main(tmp, run.build(tmp, HERE / "network_worker.rs"))
