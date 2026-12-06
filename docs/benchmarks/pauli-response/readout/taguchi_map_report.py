"""Report full-factorial contrasts and evaluate a single setup multiplier offline."""

from collections import defaultdict
import csv
import gzip
import itertools
import numpy as np
from taguchi_map import FACTORS, LEVELS, ROOT, times


def gm(x):
    return np.exp(np.mean(np.log(x)))


def write(name, rows):
    with open(ROOT / name, "w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cells():
    with open(ROOT / "map_matrix.csv") as f:
        matrix = list(csv.DictReader(f))
    assert len(matrix) == 384
    keys = [tuple(r[k] for k in (*FACTORS, "seed", "rate", "mult")) for r in matrix]
    assert len(set(keys)) == 384
    raw = defaultdict(lambda: defaultdict(list))
    with gzip.open(ROOT / "map_raw.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            raw[r["id"]][int(r["method"])].append({k: int(v) for k, v in r.items()})
    assert len(raw) == len(matrix)
    for row in matrix:
        data = raw[row["id"]]
        setup, draw = times(data)
        count = int(row["shots"])
        pick = data[5][0]["choice"]
        pred = setup + count * draw
        assert np.isclose(pred[pick], min(pred), rtol=1e-10)
        for i in range(6):
            assert [d["rep"] for d in data[i]] == list(range(7))
            for d in data[i]:
                fixed = data[d["choice"]][0]
                assert (d["digest"], d["payload"]) == (
                    fixed["digest"],
                    fixed["payload"],
                )
        totals = np.array(
            [
                [
                    sum(r[k] for k in ("source", "decision", "prep", "draw"))
                    for r in data[i]
                ]
                for i in range(6)
            ]
        )
        t = np.median(totals, axis=1)
        best = min(t[:5])
        prep = np.median([r["prep"] for r in data[4]])
        row.update(
            pick=pick,
            best=int(np.argmin(t[:5])),
            pred_setup_ns=setup[4],
            setup_ns=prep,
            setup_ratio=prep / setup[4],
            combined_ratio=t[4] / min(t[:4]),
            fixed_ratio=t[pick] / best,
            timed_ratio=t[5] / best,
            decision_us=np.median([r["decision"] for r in data[5]]) / 1000,
            avoidable_us=(t[pick] - best) / 1000,
            best_us=best / 1000,
        )
        yield row, setup, pred, t


def contrasts(rows):
    names = (*FACTORS, "rate")
    levels = (*LEVELS, (0.0, 0.04))
    out = []
    for panel in ("screen", "confirm"):
        center = [r for r in rows if r["panel"] == panel and r["mult"] == "1.0"]
        x = np.array(
            [
                [1 if r[f] == str(level[1]) else -1 for f, level in zip(names, levels)]
                for r in center
            ]
        )
        terms = [c for size in (1, 2) for c in itertools.combinations(range(5), size)]
        design = np.array([np.prod(x[:, c], axis=1) for c in terms])
        assert (design @ design.T == 64 * np.eye(len(terms))).all()
        for c, z in zip(terms, design):
            ratios = {
                k: np.exp(2 * np.mean(z * np.log([r[k] for r in center])))
                for k in ("setup_ratio", "combined_ratio", "timed_ratio")
            }
            out.append(dict(panel=panel, term="*".join(names[j] for j in c), **ratios))
    return out


def report():
    data = list(cells())
    scale = gm(
        [
            r["setup_ratio"]
            for r, *_ in data
            if r["panel"] == "screen" and r["mult"] == "1.0"
        ]
    )
    print("scale", scale)
    for r, setup, pred, t in data:
        pred[4] += (scale - 1) * setup[4]
        pick = int(pred.argmin())
        r.update(corrected_pick=pick, corrected_ratio=t[pick] / min(t[:5]))
    rows = [r for r, *_ in data]
    write("map_cells.csv", rows)
    effects = contrasts(rows)
    write("map_effects.csv", effects)
    for panel in ("screen", "confirm"):
        v = [r for r in rows if r["panel"] == panel]
        for k in ("fixed_ratio", "timed_ratio", "corrected_ratio"):
            x = [r[k] for r in v]
            print(
                panel,
                k,
                gm(x),
                np.percentile(x, 95),
                max(x),
                sum(a > 1.1 for a in x),
                sum(r[k] * r["best_us"] for r in v),
            )
        for k in ("setup_ratio", "combined_ratio"):
            print(
                k,
                [
                    (e["term"], round(e[k], 3))
                    for e in sorted(
                        [e for e in effects if e["panel"] == panel],
                        key=lambda e: -abs(np.log(e[k])),
                    )[:5]
                ],
            )
        for rank, shape, rate in itertools.product(
            ["10", "13"], ["scattered", "repeated"], ["0.0", "0.04"]
        ):
            sub = [
                r
                for r in v
                if (r["rank"], r["shape"], r["rate"]) == (rank, shape, rate)
                and r["mult"] == "1.0"
            ]
            print(
                rank,
                shape,
                rate,
                *[
                    round(gm([r[k] for r in sub]), 3)
                    for k in ("setup_ratio", "combined_ratio")
                ],
            )


if __name__ == "__main__":
    report()
