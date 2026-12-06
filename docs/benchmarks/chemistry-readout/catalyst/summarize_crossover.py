"""Aggregate matched cells and compare admission rules to the faster median."""

import csv
from collections import defaultdict
from statistics import median
import sys


def cells(path):
    groups = defaultdict(lambda: defaultdict(list))
    with open(path) as f:
        for r in csv.DictReader(f):
            assert float(r["ms"]) > 0 and float(r["peak_MiB"]) > 0
            assert (
                0
                <= float(r["error"])
                < (1e-12 if r["route"] == "ConstrainedPaths" else 1e-6)
            )
            key = (
                int(r["width"]),
                int(r["seed"]),
                r["family"],
                int(r["depth"]),
                int(r["batch"]),
                int(r["distinct"]),
                r["order"],
            )
            groups[key][r["policy"]].append(r)
    for key, group in groups.items():
        assert set(group) in ({"skip", "force"}, {"old", "new"})
        for rows in group.values():
            assert sorted(int(r["rep"]) for r in rows) == [0, 1, 2]
            assert len(set(r["route"] for r in rows)) == 1
        r = rows[0]
        meta = {
            k: float(r.get(k) or 0)
            for k in ("visits", "costed", "paths", "shared", "varying")
        }
        meta["work"] = meta["paths"] * meta["costed"]
        if meta["paths"]:
            assert meta["paths"] <= 2 ** int(key[2].split("-")[-1])
            assert meta["costed"] == key[5]
        routes = {p: v[0]["route"] for p, v in group.items()}
        times = {p: median(float(r["ms"]) for r in v) for p, v in group.items()}
        rss = {p: median(float(r["peak_MiB"]) for r in v) for p, v in group.items()}
        yield key, meta, routes, times, rss


def report(path):
    bins = defaultdict(list)
    eligible = 0
    total = 0
    for k, x, r, t, _ in cells(path):
        total += 1
        if not x["paths"]:
            continue
        eligible += 1
        ratio = x["work"] / (1 << k[0])
        a, b = ("skip", "force") if "force" in t else ("old", "new")
        bins[k[0], k[3], ratio].append(t[a] / t[b])
    print(path, eligible, total)
    for k, v in sorted(bins.items()):
        print(*k, len(v), *(round(x, 2) for x in (min(v), median(v), max(v))))


if __name__ == "__main__":
    report(sys.argv[1])
