"""Validate public circuit results and summarize both gains and losses."""

from itertools import product
from statistics import median
from summarize_convergence import read

families = ("small", "medium", "late", "full", "mixed", "phase")
seeds = ("311", "312", "313")


def check():
    rows = read(
        "circuit_checks.csv",
        ("width", "family", "seed"),
        set(product(("8", "12", "18"), families, seeds)),
    )
    for r in rows:
        assert int(r["states"]) == (int(r["gates"]) if r["width"] != "18" else 1)
        assert float(r["max_error"]) < 1e-12
    print(
        "state checks",
        sum(int(r["states"]) for r in rows),
        "max error",
        max(float(r["max_error"]) for r in rows),
    )


def time():
    import csv

    with open("circuit_sector.csv") as f:
        rows = list(csv.DictReader(f))
    keys = ("family", "seed", "rep", "mode")
    modes = ("auto", "sector")
    expected = set(product(families, seeds, ("0", "1", "2"), modes))
    assert (
        len(rows) == len(expected)
        and {tuple(r[k] for k in keys) for r in rows} == expected
    )
    for r in rows:
        assert (
            r["width"] == "18" and float(r["seconds"]) > 0 and float(r["peak_MiB"]) > 0
        )
        assert 0 <= float(r["error"]) < (1e-12 if r["mode"] == "sector" else 1e-6)
    for f in families:
        cells = []
        for mode in modes:
            group = [x for x in rows if x["family"] == f and x["mode"] == mode]
            cells.extend(
                [
                    round(1000 * median(float(x["seconds"]) for x in group), 4),
                    round(median(float(x["peak_MiB"]) for x in group), 2),
                ]
            )
        print(f, *cells)


if __name__ == "__main__":
    check()
    time()


def cross():
    import csv

    with open("circuit_cross.csv") as f:
        rows = list(csv.DictReader(f))
    keys = ("width", "deficit", "seed", "rep", "mode")
    widths = ("16", "18", "20")
    deficits = ("0", "1", "2", "4")
    modes = ("auto", "sector")
    expected = set(
        product(widths, deficits, ("901", "902", "903"), ("0", "1", "2"), modes)
    )
    assert (
        len(rows) == len(expected)
        and {tuple(x[k] for k in keys) for x in rows} == expected
    )
    for r in rows:
        assert float(r["seconds"]) > 0 and float(r["peak_MiB"]) > 0
        assert 0 <= float(r["error"]) < (1e-12 if r["mode"] == "sector" else 1e-6)
    for w, d in product(widths, deficits):
        t = []
        for m in modes:
            g = [r for r in rows if (r["width"], r["deficit"], r["mode"]) == (w, d, m)]
            t.append(1000 * median(float(x["seconds"]) for x in g))
        print(w, d, *(round(x, 3) for x in t), round(t[0] / t[1], 2))


if __name__ == "__main__":
    cross()
