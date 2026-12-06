import csv
import sys
from itertools import product
from collections import defaultdict
from statistics import median


def report(path):
    seeds = [1101, 1102, 1103] if "final" not in path else [1141, 1142, 1143]
    expected = set(
        product(
            [12, 16],
            seeds,
            [-1, 0, 1],
            ["early", "late", "random"],
            range(3),
            ["old", "new"],
        )
    )
    cells = defaultdict(lambda: defaultdict(list))
    with open(path) as f:
        for r in csv.DictReader(f):
            w, s, d, o, rep, v = (
                int(r["width"]),
                int(r["seed"]),
                int(r["delta"]),
                r["order"],
                int(r["rep"]),
                r["version"],
            )
            expected.remove((w, s, d, o, rep, v))
            assert (r["route"] == "ConstrainedPaths") == (d <= 0)
            assert 0 <= float(r["max_error"]) < (1e-12 if d <= 0 else 1e-6)
            assert float(r["ms"]) > 0 and float(r["peak_MiB"]) > 0
            cells[w, d, o][v].append(float(r["ms"]))
    assert not expected
    for k, c in sorted(cells.items()):
        print(*k, *(round(median(c[v]), 3) for v in ["old", "new"]))


if __name__ == "__main__":
    report(sys.argv[1])
