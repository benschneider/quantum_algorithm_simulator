"""Check paired cells, the independent layout run and wide-reference errors."""

import csv
from itertools import product
from separator_panel import SHAPES, design
from summarize_factor import cells
from summarize_crossover import cells as cross
from validate_crossover import expected


def rows(file):
    with open(file) as f:
        return list(csv.DictReader(f))


def layout(r):
    assert 0 < int(r["residual"]) <= 6
    assert 2 <= int(r["bits"]) - int(r["residual"])
    assert int(r["prep"]) <= min(32768, 4 * int(r["batch"]))
    assert int(r["max_rank"]) <= 8


if __name__ == "__main__":
    assert {k for k, *_ in cells("partial_development.csv")} == {
        k for k, *_ in cells("factor_confirm.csv")
    }
    for panel in ["screen", "confirm"]:
        sizes, seeds = design(panel)
        keys = {
            (w, f"{p}-{shape}", n, s)
            for (w, p), shape, s in product(sizes, SHAPES, seeds)
            for n in [512, min(1 << w, 65536)]
        }
        routes = {k: r["new"] for k, r, *_ in cells("partial_" + panel + ".csv")}
        assert set(routes) == keys
    for r in rows("partial_trace.csv"):
        k = int(r["width"]), r["family"], int(r["batch"]), int(r["seed"])
        assert routes.pop(k) == r["route"]
        if r["route"] == "PartialPaths":
            layout(r)
    assert not routes
    assert {k for k, *_ in cross("partial_cross.csv")} == expected("final")
    assert all(
        float(r["error"]) < 1e-12
        for r in rows("partial_cross.csv")
        if r["route"] == "PartialPaths"
    )
    keys = {
        (w, s, n, i)
        for w, s, n, i in product(
            [12, 18, 24, 36, 48], [1411, 1412], [4096, 65536], range(3)
        )
        if n <= 1 << w
    }
    for r in rows("partial_wide.csv"):
        k = (int(r["width"]), int(r["seed"]), int(r["batch"]), int(r["rep"]))
        keys.remove(k)
        assert float(r["ms"]) > 0 and float(r["peak_MiB"]) > 0
        if k[0] >= 24:
            assert r["route"] == "PartialPaths"
        if r["route"] == "PartialPaths":
            layout(r)
            assert (
                0 <= float(r["relative_l2"]) < 1e-12 and 0 <= float(r["max_rel"]) < 1e-8
            )
    assert not keys
    print("Panels complete")
