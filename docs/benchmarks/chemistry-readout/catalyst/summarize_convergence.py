"""Check complete diagnostic panels and summarize them without chemistry dependencies."""

import csv
from itertools import product
from math import isfinite
from statistics import median


def read(path, keys, expected):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    found = {tuple(r[k] for k in keys) for r in rows}
    assert len(rows) == len(found) and found == expected
    for r in rows:
        for k, v in r.items():
            if k not in keys and v:
                assert isfinite(float(v))
    return rows


geoms = {
    (str(e), str(w))
    for far in (12.0, 24.0)
    for e, w in product((2.0, far), (2.8, 3.6, far))
}
sizes = ("4", "6")
seeds = tuple(map(str, range(311, 316)))
overlaps = ("0.99", "0.1", "0.0")


def branches():
    rows = read(
        "convergence.csv",
        ("ethylene_A", "water_A", "orbitals"),
        {(*g, n) for g, n in product(geoms, sizes)},
    )
    for n in sizes:
        group = [r for r in rows if r["orbitals"] == n]
        assert max(abs(float(r["visible_after"]) - 1) for r in group) < 1e-12
        print(
            n,
            "rebind",
            median(float(r["visible_before"]) for r in group),
            median(int(r["calls"]) for r in group),
            max(abs(float(r["error_Eh"])) for r in group),
        )


def charts():
    panel = {("molecule", n, "/".join(g)) for n, g in product(sizes, geoms)} | {
        ("projector", x, s) for x, s in product(overlaps, seeds)
    }
    for path, modes in [
        ("haar.csv", ("balanced", "haar")),
        ("chart.csv", ("stereo", "normalized")),
    ]:
        rows = read(
            path,
            ("family", "group", "case", "mode"),
            {(*p, m) for p, m in product(panel, modes)},
        )
        for x, m in product(sizes + overlaps, modes):
            group = [r for r in rows if (r["group"], r["mode"]) == (x, m)]
            err = max(float(r["error"]) for r in group)
            if x == "0.0":
                assert all(abs(float(r["error"]) - 1) < 1e-12 for r in group)
            else:
                assert err < 1e-8
            print(x, m, median(int(r["calls"]) for r in group), err)


def curvature():
    families = ("flat", "broad", "shallow", "ground", "degenerate")
    budgets = ("2", "8", "16", "32")
    methods = ("random", "krylov")
    rows = read(
        "curvature.csv",
        ("n", "seed", "family", "budget", "method"),
        set(product(("128", "512"), seeds, families, budgets, methods)),
    )
    for r in rows:
        assert int(r["products"]) <= int(r["budget"]) + 2
        energy = float(r["energy"])
        assert float(r["exact"]) - 1e-12 <= energy <= 0
        assert (energy < -1e-10) == bool(int(r["accepted"]))
    for f, m in product(families, methods):
        row = []
        for b in budgets:
            g = [
                r for r in rows if (r["family"], r["method"], r["budget"]) == (f, m, b)
            ]
            row.append(sum(int(r["accepted"]) for r in g))
        print(
            f,
            m,
            row,
            "max gap at 32",
            max(abs(float(r["energy"]) - float(r["exact"])) for r in g),
        )


if __name__ == "__main__":
    branches()
    charts()
    curvature()
