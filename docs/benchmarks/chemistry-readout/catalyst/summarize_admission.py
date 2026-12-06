"""Summarize the paired admission panels and chunk workaround."""

from collections import defaultdict
import csv
from statistics import median


def read(file, group):
    cells = defaultdict(lambda: defaultdict(list))
    with open(file) as f:
        for r in csv.DictReader(f):
            key = tuple(r.get(k, "65536") for k in ("width", "shape", "seed", "batch"))
            cells[key][r[group]].append(r)
    return cells


def med(rows, field):
    return median(float(r[field]) for r in rows)


def summarize():
    admitted = set()
    for panel in ("confirm", "limits"):
        data = read("admission_" + panel + ".csv", "version")
        ratios = []
        stayed = []
        gained = []
        for k, v in data.items():
            a, b = v["old"], v["new"]
            for rows in (a, b):
                assert len(rows) == (5 if rows[0]["ms"] else 1)
            if a[0]["ms"]:
                assert all(
                    a[0][s] == b[0][s]
                    for s in ("route", "products", "flat_products", "lanes")
                )
                ratios.append(med(a, "ms") / med(b, "ms"))
            elif b[0]["ms"]:
                gained.append(k)
            else:
                stayed.append(k)
        admitted.update(gained)
        print(
            panel,
            len(ratios),
            len(gained),
            len(stayed),
            min(ratios),
            median(ratios),
            max(ratios),
        )
    d = read("admission_chunks.csv", "mode")
    assert admitted == set(d)
    ratios = []
    for k, v in sorted(d.items()):
        assert len(v["chunked"]) == len(v["auto"]) == 7
        vals = [med(v[m], f) for f in ("ms", "peak_MiB") for m in ("chunked", "auto")]
        ratios.append(vals[0] / vals[1])
        print(" | ".join(k[:3]), "|", " | ".join(f"{n:.2f}" for n in vals))
    rows = [r for v in d.values() for r in v["auto"]]
    print(
        "ratio",
        min(ratios),
        median(ratios),
        max(ratios),
        "wins",
        sum(x > 1 for x in ratios),
    )
    for f in ["peak_MiB", "max_abs", "rel_l2", "max_rel"]:
        print(f, max(float(r[f]) for r in rows))


if __name__ == "__main__":
    summarize()
