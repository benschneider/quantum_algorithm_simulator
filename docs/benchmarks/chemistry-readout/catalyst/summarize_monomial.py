import csv
import sys
from itertools import product
from statistics import median
from math import isfinite
from summarize_circuit import families, seeds


def run(path):
    with open(path) as f:
        r = list(csv.DictReader(f))
    modes = sorted({x["mode"] for x in r})
    sizes = ("1", "256", "4096", "65536")
    keys = ("family", "seed", "batch", "rep", "mode")
    expected = set(product(families, seeds, sizes, ("0", "1", "2"), modes))
    assert (
        r
        and len(r) == len(expected)
        and {tuple(x[k] for k in keys) for x in r} == expected
    )
    for x in r:
        assert 0 <= float(x["max_error"]) < 1e-6
        assert all(
            isfinite(float(x[k])) and float(x[k]) > 0 for k in ("ms", "peak_MiB")
        )
    for family, m in product(families, modes):
        g = [x for x in r if x["family"] == family and x["mode"] == m]
        print(
            family,
            m,
            *(
                round(median(float(x["ms"]) for x in g if x["batch"] == b), 3)
                for b in sizes
            ),
        )


if __name__ == "__main__":
    run(sys.argv[1])
