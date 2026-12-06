"""Time both policies on a fresh L9 with two process blocks."""

import csv
import gzip
import itertools
from collections import defaultdict
import random
from pathlib import Path
import sys
import numpy as np
from taguchi_map import measure, times, ROOT, COLS, FEATURES, weights
from taguchi_cross import circuit, sample
from taguchi_map_report import write, gm

SCALE = 1.25


def matrix(exe):
    rows = []
    for a, b, seed, rate in itertools.product(
        range(3), range(3), [581, 582], [0.0, 0.02]
    ):
        case = dict(
            wires=[48, 96, 144][a],
            rank=[9, 12, 14][b],
            words=1 + (a + b) % 3,
            shape=["repeated", "scattered", "pairs"][(a + 2 * b) % 3],
            seed=seed,
            rate=rate,
        )
        setup, draw = times(measure(exe, case, 1))
        assert (draw[:4] > draw[4]).all()
        cross = max((setup[4] - setup[:4]) / (draw[:4] - draw[4]))
        assert 2 < cross
        for mult in (0.6, 1.1, 1.4, 2.0):
            rows.append(
                dict(
                    id=len(rows),
                    **case,
                    cross=cross,
                    mult=mult,
                    shots=round(mult * cross),
                )
            )
    return rows


def run(exe):
    cases = matrix(exe)
    write("map_transfer_matrix.csv", cases)
    spec = "uniform_cost," + ",".join(map(str, [*weights(), SCALE]))
    with gzip.open(ROOT / "map_transfer_raw.csv.gz", "wt") as f:
        w = csv.DictWriter(
            f, fieldnames=["id", "block", "rep", *COLS, *FEATURES], lineterminator="\n"
        )
        w.writeheader()
        for block in range(2):
            random.Random(37658 + block).shuffle(cases)
            for case in cases:
                _, _, lines = sample(exe, *circuit(case), case["shots"], spec, 1 << 20)
                reps = defaultdict(int)
                for line in lines:
                    d = dict(zip(COLS + FEATURES, map(int, line.split()), strict=True))
                    w.writerow(
                        dict(id=case["id"], block=block, rep=reps[d["method"]], **d)
                    )
                    reps[d["method"]] += 1
                assert [reps[i] for i in range(7)] == [7] * 7


def report():
    with open(ROOT / "map_transfer_matrix.csv") as f:
        cases = list(csv.DictReader(f))
    data = defaultdict(lambda: defaultdict(list))
    sig = {}
    with gzip.open(ROOT / "map_transfer_raw.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            stamp = (r["digest"], r["payload"])
            assert sig.setdefault((r["id"], r["choice"]), stamp) == stamp
            data[r["id"]][int(r["method"])].append({k: int(v) for k, v in r.items()})
    assert len(data) == len(cases) == 144
    for row in cases:
        v = data[row["id"]]

        def median(i, *keys):
            assert [(r["block"], r["rep"]) for r in v[i]] == list(
                itertools.product(range(2), range(7))
            )
            return np.median([sum(r[k] for k in keys) for r in v[i]]) / 1000

        t = [median(i, "source", "decision", "prep", "draw") for i in range(7)]
        best = min(t[:5])
        setup, draw = times(v)
        row.update(best_us=best, best=t.index(best))
        for i, label, scale in [(5, "old", 1.0), (6, "new", SCALE)]:
            p = setup + int(row["shots"]) * draw
            p[4] += setup[4] * (scale - 1)
            pick = int(p.argmin())
            assert all(r["choice"] == pick for r in v[i])
            row.update(
                {
                    label + "_us": t[i],
                    label + "_decision_us": median(i, "decision"),
                    label + "_pick": pick,
                    label + "_ratio": t[i] / best,
                    label + "_fixed": t[pick] / best,
                }
            )
    write("map_transfer_cells.csv", cases)
    for k, sub in [
        ("all", cases),
        ("changed", [r for r in cases if r["old_pick"] != r["new_pick"]]),
    ] + [
        (val, [r for r in cases if r[key] == val])
        for key in ("mult", "rank", "shape")
        for val in sorted({r[key] for r in cases})
    ]:
        print(k, len(sub))
        for label in ("old", "new"):
            r = [v[label + "_ratio"] for v in sub]
            print(
                label,
                *(
                    round(n, 4)
                    for n in [
                        gm(r),
                        np.percentile(r, 95),
                        max(r),
                        sum(x > 1.1 for x in r),
                        sum(v[label + "_us"] for v in sub) / 1000,
                        np.median([v[label + "_decision_us"] for v in sub]),
                    ]
                ),
            )
    worst = max(cases, key=lambda r: r["new_us"] / r["old_us"])
    print("worst direct", worst)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        run(Path(sys.argv[1]).resolve())
    report()
