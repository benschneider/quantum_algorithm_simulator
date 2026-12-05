"""Compare planning coverage and record public plan costs after fusion."""

import csv
from pathlib import Path
import shutil
import sys
import tempfile

from network_sweep import HERE, graph, run
from planning_sweep import detail


def profile(tmp, old, output):
    source = (HERE / "network_worker.rs").read_text()
    # Generate a diagnostic worker from the ordinary driver.
    pos = source.index('print!("{} ", plan.as_ref().map_or(0, |p| p.assignments()));')
    source = (
        source[:pos]
        + 'print!("{} ",plan.as_ref().map_or(0,|p|p.input_visits()));'
        + source[pos:]
    )
    rs = tmp / "network_worker.rs"
    rs.write_text(source)
    shutil.copy(HERE / "neighborhoods.rs", tmp)
    new = run.build(tmp, rs)
    survey = csv.writer(sys.stdout, lineterminator="\n")
    survey.writerow(
        "n seed classes declined_edges smaller_arenas max_bytes_before max_bytes_after".split()
    )
    (tmp / "points").write_text("0 " * 10)
    for n, seed in [(4096, 311), (4096, 809), (4096, 1259), (8192, 311)]:
        edges = graph(n, True, seed)
        (tmp / "edges").write_text(f"{n}\n" + "\n".join(f"{a} {b}" for a, b in edges))
        before = detail(tmp, old)
        after = detail(tmp, new)
        assert sum(r[1] for r in before) == len(edges)
        for x, y in zip(before, after, strict=True):
            assert x[:-1] == y[1:-1] and x[-1] >= y[-1]
        survey.writerow(
            [
                n,
                seed,
                len(before),
                sum(x[1] for x in before if not x[0]),
                sum(x[-1] > y[-1] for x, y in zip(before, after)),
                max(x[-1] for x in before),
                max(y[-1] for y in after),
            ]
        )
        if (n, seed) == (4096, 311):
            with (HERE / "storage/profile.csv").open() as f, output.open("w") as g:
                writer = csv.writer(g, lineterminator="\n")
                writer.writerow(
                    "id assignments bytes_before bytes_after visits_before visits_after removed_entries".split()
                )
                for j, (row, x, y) in enumerate(
                    zip(csv.DictReader(f), before, after, strict=True)
                ):
                    r = {k: int(v) for k, v in row.items()}
                    assert r["id"] == j and x[-1] == 16 * (
                        r["entries"] + r["largest_product"]
                    )
                    change = (x[-1] - y[-1]) // 16
                    assert x[0] * change == r["visits"] - y[0]
                    assert change <= r["unary_input_entries"]
                    writer.writerow([j, x[0], x[-1], y[-1], r["visits"], y[0], change])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as raw:
        profile(Path(raw), Path(sys.argv[1]), Path(sys.argv[2]))
