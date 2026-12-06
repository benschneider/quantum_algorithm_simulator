"""Map the combined lookup transition in a complementary pair of L8 fractions."""

import csv
import gzip
import itertools
import random
import sys
from pathlib import Path
import numpy as np
from taguchi_cross import measure, weights, FEATURES, COLS, ROOT

FACTORS = ("wires", "rank", "words", "shape")
LEVELS = ((72, 120), (10, 13), (1, 2), ("scattered", "repeated"))


def designs():
    for a, b, c, fraction in itertools.product(range(2), repeat=4):
        d = a ^ b ^ c ^ fraction
        yield dict(
            fraction=fraction,
            **{k: levels[i] for k, levels, i in zip(FACTORS, LEVELS, (a, b, c, d))},
        )


def times(data):
    w = weights()
    x = np.array([[data[i][0][f] for f in FEATURES] for i in range(5)])
    assert x[4, 3] > 0 and (x[:4, 3] == 0).all()
    return x[:, :5] @ w[:5], x[:, 5:] @ w[5:]


def matrix(exe):
    rows = []
    for base, seed, rate in itertools.product(
        designs(), [541, 542, 561, 562], [0.0, 0.04]
    ):
        case = dict(
            **base, seed=seed, rate=rate, panel="screen" if seed < 560 else "confirm"
        )
        setup, draw = times(measure(exe, case, 1))
        assert (draw[:4] > draw[4]).all()
        cross = max((setup[4] - setup[:4]) / (draw[:4] - draw[4]))
        assert 2 < cross < 32768
        for mult in [0.8, 1.0, 1.25]:
            rows.append(dict(**case, cross=cross, mult=mult, shots=round(mult * cross)))
    random.Random(37655).shuffle(rows)
    return rows


def run(exe):
    cases = matrix(exe)
    with open(ROOT / "map_matrix.csv", "w") as f:
        w = csv.DictWriter(f, fieldnames=["id", *cases[0]], lineterminator="\n")
        w.writeheader()
        w.writerows(dict(id=i, **r) for i, r in enumerate(cases))
    with gzip.open(ROOT / "map_raw.csv.gz", "wt") as f:
        w = csv.DictWriter(
            f, fieldnames=["id", "rep", *COLS, *FEATURES], lineterminator="\n"
        )
        w.writeheader()
        for i, case in enumerate(cases):
            data = measure(exe, case, case["shots"])
            signatures = {}
            for method, runs in data.items():
                for rep, r in enumerate(runs):
                    stamp = (r["digest"], r["payload"])
                    assert signatures.setdefault(r["choice"], stamp) == stamp
                    w.writerow(dict(id=i, rep=rep, **r))


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve())
