"""Check complete trials, including preflight refusals, and report paired data."""

import csv
import sys
from collections import defaultdict
from itertools import product
from statistics import median
from frontier_oracle import design


def expected(panel):
    if panel == "chain":
        return {
            (6 * p, p, "chain", s, n)
            for p, s, n in product([3, 4, 6, 8], [1411, 1412], [4096, 65536])
        }
    return {(w, p, shape, s, n) for (w, p), shape, s, n in design(panel)}


def cells(file):
    groups = defaultdict(lambda: defaultdict(list))
    with open(file) as f:
        for row in csv.DictReader(f):
            k = tuple(
                int(row[x]) if x != "shape" else row[x]
                for x in ("width", "parts", "shape", "seed", "batch")
            )
            groups[k][row["version"]].append(row)
    assert expected(file.split("_")[-1].split(".")[0]) == set(groups)
    for k, g in groups.items():
        assert set(g) == {"old", "new"}
        meta = {}
        for v, rows in g.items():
            r = rows[0]
            if r["route"] == "declined":
                assert len(rows) == 1 and not r["ms"]
                meta[v] = None
                continue
            assert sorted(int(x["rep"]) for x in rows) == list(range(5))
            for x in rows:
                assert x["route"] == r["route"]
                assert 0 <= float(x["max_abs"]) < 1e-6
                if x["route"] in ("PartialPaths", "FactoredPaths", "ConstrainedPaths"):
                    assert 0 <= float(x["rel_l2"]) < 1e-12
                if x["products"]:
                    assert 2 * int(x["products"]) <= int(x["flat_products"])
            meta[v] = dict(r)
            for name in ("ms", "peak_MiB"):
                meta[v][name] = median(float(x[name]) for x in rows)
        yield k, meta["old"], meta["new"]


def report(file):
    all = list(cells(file))
    active = [(a["ms"] / b["ms"], k) for k, a, b in all if a and b and b["products"]]
    print(
        file,
        len(all),
        "cells,",
        sum(a is None for k, a, b in all),
        sum(b is None for k, a, b in all),
        "declines,",
        len(active),
        "active, losses",
        sum(r < 1 for r, k in active),
        "median",
        median(r for r, k in active),
        "worst",
        min(active),
    )
    for k, a, b in sorted(all):
        if a and b and k[-1] == 65536:
            print(
                *k,
                round(a["ms"], 3),
                round(b["ms"], 3),
                b["residual"],
                b["lanes"],
                b["products"],
                b["flat_products"],
            )


if __name__ == "__main__":
    for f in sys.argv[1:]:
        report(f)
