from collections import defaultdict
from statistics import median
import csv
import sys


def cells(path):
    groups = defaultdict(lambda: defaultdict(list))
    with open(path) as f:
        for row in csv.DictReader(f):
            k = int(row["width"]), row["family"], int(row["batch"]), int(row["seed"])
            assert (
                0
                <= float(row.get("max_error", row.get("error")))
                < (1e-12 if row["route"] in ("FactoredPaths", "PartialPaths") else 1e-6)
            )
            groups[k][row.get("version", row.get("policy"))].append(row)
    for k, g in groups.items():
        assert set(g) == {"old", "new"}
        for rows in g.values():
            assert sorted(int(r["rep"]) for r in rows) == [0, 1, 2]
            assert len(set(r["route"] for r in rows)) == 1
        route = {p: a[0]["route"] for p, a in g.items()}
        t = {p: median(float(r["ms"]) for r in a) for p, a in g.items()}
        m = {p: median(float(r["peak_MiB"]) for r in a) for p, a in g.items()}
        yield k, route, t, m


def report(path, method="FactoredPaths"):
    summary = defaultdict(list)
    ratios = []
    changed = 0
    for k, r, t, m in cells(path):
        change = r["new"] == method
        changed += change
        if change:
            ratios.append((t["old"] / t["new"], k))
        summary[k[:3]].append([t["old"], t["new"], m["old"], m["new"], change])
    print(
        path,
        changed,
        "changed, median",
        median(g for g, k in ratios),
        "worst",
        min(ratios),
        "losses",
        sum(g < 1 for g, k in ratios),
    )
    for k, v in sorted(summary.items()):
        print(
            *k,
            *[round(median(c[i] for c in v), 3) for i in range(4)],
            sum(c[4] for c in v),
        )


if __name__ == "__main__":
    report(*sys.argv[1:])
