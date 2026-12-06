"""Compute matched pair and nonadditive energies in kJ/mol."""

import csv
import sys
from itertools import product
from math import isfinite


def summarize(paths):
    groups = {}
    for path in paths:
        with open(path) as f:
            for row in csv.DictReader(f):
                g = groups.setdefault(
                    (row["basis"], row["orientation"], row["water_A"]), {}
                )
                assert row["subset"] not in g
                g[row["subset"]] = row
    assert set(groups) == set(
        product(("def2-svp", "def2-tzvp"), ("out", "toward"), ("2.8", "3.6"))
    )
    print("basis,orientation,water_A,method,direct,three_body,total")
    for group, g in sorted(groups.items()):
        assert set(g) == {"P", "E", "W", "PE", "PW", "EW", "PEW"}
        assert len({(v["nao"], v["naux"]) for v in g.values()}) == 1
        for method in ("rhf_Eh", "mp2_Eh"):
            y = {k: float(v[method]) for k, v in g.items()}
            assert all(map(isfinite, y.values()))
            direct = y["EW"] - y["E"] - y["W"]
            total = y["PEW"] - y["PE"] - y["PW"] + y["P"]
            three = y["PEW"] - y["PE"] - y["PW"] - y["EW"] + y["P"] + y["E"] + y["W"]
            assert abs(total - direct - three) < 1e-11
            print(
                *group,
                method[:3],
                *(f"{v * 2625.49964:.3f}" for v in (direct, three, total)),
                sep=",",
            )


if __name__ == "__main__":
    summarize(sys.argv[1:])
