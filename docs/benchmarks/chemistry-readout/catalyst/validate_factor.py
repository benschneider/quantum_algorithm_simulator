"""Check complete panels and per-route numerical bounds."""

import csv
from itertools import product
from summarize_factor import cells
from summarize_crossover import cells as cross
from validate_crossover import expected


def panel(file, final):
    sizes = (
        [(14, 2), (15, 3), (18, 3), (20, 5)]
        if final
        else [(12, 2), (16, 2), (16, 4), (20, 4)]
    )
    seeds = [1321, 1322, 1323] if final else [1301, 1302]
    keys = {
        (w, f"{p}-{bridge}", n, s)
        for (w, p), bridge, s in product(sizes, ["before", "after", "none"], seeds)
        for n in [512, 4096, min(65536, 1 << w)]
    }
    for k, r, t, m in cells(file):
        keys.remove(k)
        if final:
            assert (r["new"] == "FactoredPaths") == ("before" not in k[1])
    assert not keys


if __name__ == "__main__":
    for file in ["factor_screen.csv", "merged_screen.csv", "factor_confirm.csv"]:
        panel(file, "confirm" in file)
    for file in ["factor_stress.csv", "factor_final_stress.csv", "factor_grouped.csv"]:
        assert {k for k, *_ in cross(file)} == expected("stress")
        list(cells(file))
    for file in [
        "factor_compatibility.csv",
        "merged_compatibility.csv",
        "factor_final_compatibility.csv",
    ]:
        keys = set(
            product(
                [12, 16, 20],
                [1121, 1122, 1123],
                ["late", "small-spread-8", "small-tail-12", "full-spread-4"],
                ["supported", "repeated", "uniform"],
                range(3),
                ["old", "new"],
            )
        )
        with open(file) as source:
            for r in csv.DictReader(source):
                keys.remove(
                    (
                        int(r["width"]),
                        int(r["seed"]),
                        r["family"],
                        r["distribution"],
                        int(r["rep"]),
                        r["version"],
                    )
                )
                assert (
                    0
                    <= float(r["max_error"])
                    < (1e-12 if r["route"] == "FactoredPaths" else 1e-6)
                )
        assert not keys
    keys = {
        (w, s, n, r)
        for w, s, n, r in product(
            [12, 18, 24, 36, 48], [1351, 1352], [4096, 65536], range(3)
        )
        if n <= 1 << w
    }
    with open("factor_wide.csv") as source:
        for r in csv.DictReader(source):
            w = int(r["width"])
            keys.remove((w, int(r["seed"]), int(r["batch"]), int(r["rep"])))
            assert int(r["nonzero"]) == int(r["batch"])
            if w >= 24:
                assert r["route"] == "FactoredPaths"
            if r["route"] == "FactoredPaths":
                assert (
                    0 <= float(r["relative_l2"]) < 1e-12
                    and 0 <= float(r["max_rel"]) < 1e-9
                )
    assert not keys
    print("Panels complete")
