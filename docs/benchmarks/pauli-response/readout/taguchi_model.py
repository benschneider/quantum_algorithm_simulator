"""Freeze Taguchi forecasts before confirmation and report predictive checks."""

import itertools
import sys
import numpy as np
from taguchi import read, write, GRID, NAMES


def key(row):
    return tuple(int(row[v]) for v in "abc")


def scores(flow, phase, seeds=None):
    data = read(f"{flow}_{phase}.csv")
    plan = [
        r for r in read("matrix.csv") if r["workflow"] == flow and r["phase"] == phase
    ]
    assert len(plan) == len(data) and all(
        all(v == d[k] for k, v in p.items()) for p, d in zip(plan, data)
    )
    groups = {}
    for row in data:
        if seeds is None or int(row["seed"]) in seeds:
            groups.setdefault(key(row), []).append(
                float(row["wall_ms" if flow == "fit" else "rmse"])
            )
    return {k: -10 * np.log10(np.mean(np.square(v))) for k, v in sorted(groups.items())}


def features(x, model, flow):
    k = 2 if flow == "fit" else 3
    terms = []
    for i, v in enumerate(x):
        if k == 3 and (model != "linear" or i == 2):
            terms.append([v - 1, 3 * (v - 1) ** 2 - 2])
        else:
            terms.append([2 * v / (k - 1) - 1])
    row = [1] + sum(terms, [])
    if model == "pairs":
        for a, b in itertools.combinations(terms, 2):
            row.extend(x * y for x in a for y in b)
    return row


def predict(flow, data, model):
    grid = GRID(2 if flow == "fit" else 3)
    x = np.array([features(k, model, flow) for k in data])
    beta, _, rank, _ = np.linalg.lstsq(x, list(data.values()), rcond=None)
    assert rank == x.shape[1]
    return {k: np.dot(features(k, model, flow), beta) for k in grid}


def freeze():
    rows = []
    effects = []
    for flow in NAMES:
        data = scores(flow, "screen")
        for i, name in enumerate(NAMES[flow]):
            for v in sorted({x[i] for x in data}):
                effects.append(
                    dict(
                        workflow=flow,
                        factor=name,
                        level=v,
                        mean_db=np.mean([y for x, y in data.items() if x[i] == v]),
                    )
                )
        for model in ["linear", "levels"]:
            pred = predict(flow, data, model)
            print(flow, model, max(pred, key=pred.get))
            for (a, b, c), y in pred.items():
                rows.append(dict(workflow=flow, model=model, a=a, b=b, c=c, pred_db=y))
    write("forecast.csv", rows)
    write("effects.csv", effects)


def assess():
    results = []
    cells = []
    for flow in NAMES:
        full = scores(flow, "confirm")
        train = scores(flow, "confirm", [301, 302])
        test = scores(flow, "confirm", [303, 304])
        for (a, b, c), y in full.items():
            cells.append(
                dict(workflow=flow, a=a, b=b, c=c, score_db=y, rms=10 ** (-y / 20))
            )
        for stage, models in [
            ("screen", ["linear", "levels"]),
            ("followup", ["linear", "levels", "pairs"]),
        ]:
            actual = full if stage == "screen" else test
            for model in models:
                if stage == "screen":
                    pred = {
                        key(r): float(r["pred_db"])
                        for r in read("forecast.csv")
                        if r["workflow"] == flow and r["model"] == model
                    }
                    expected = predict(flow, scores(flow, "screen"), model)
                    assert all(abs(pred[k] - v) < 1e-9 for k, v in expected.items())
                else:
                    pred = predict(flow, train, model)
                for budget in [-1] if flow == "fit" else [-1, 0, 1, 2]:
                    keys = [k for k in actual if budget == -1 or k[1] == budget]
                    pick = max(keys, key=pred.get)
                    best = max(keys, key=actual.get)

                    def rms(k):
                        return 10 ** (-actual[k] / 20)

                    results.append(
                        dict(
                            workflow=flow,
                            stage=stage,
                            model=model,
                            budget=budget,
                            pick="".join(map(str, pick)),
                            best="".join(map(str, best)),
                            error_db=np.mean([(pred[k] - actual[k]) ** 2 for k in keys])
                            ** 0.5,
                            pick_rms=rms(pick),
                            best_rms=rms(best),
                            ratio=rms(pick) / rms(best),
                        )
                    )
    write("validation.csv", results)
    write("cells.csv", cells)


if __name__ == "__main__":
    {"freeze": freeze, "assess": assess}[sys.argv[1]]()
