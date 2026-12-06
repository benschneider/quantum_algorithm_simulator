"""Target actual intersections on the lower envelope of frozen lookup costs."""

import csv
import gzip
import hashlib
import itertools
from pathlib import Path
import sys

import numpy as np
from joint_sampling import sample
from taguchi import ROOT, read, write
from taguchi_sampling import fixture
from taguchi_cost import COLS, FEATURES


def weights():
    return np.array([float(v["ns"]) for v in read("cost_weights.csv")])


def circuit(case):
    n, r, seed, words = [int(case[k]) for k in ["wires", "rank", "seed", "words"]]
    n, g, rows, p, _ = fixture(n, r, case["shape"], seed)
    rng = np.random.default_rng([37646, seed, r])
    rows += [
        [j for j in range(r) if mask >> j & 1]
        for mask in rng.integers(1, 1 << r, 64 * (words - 1))
    ]
    return n, g, rows, p, float(case["rate"])


def measure(exe, case, count):
    spec = "uniform_cost," + ",".join(map(str, weights()))
    _, _, lines = sample(exe, *circuit(case), count, spec, 1 << 20)
    result = {}
    for line in lines:
        d = dict(zip(COLS + FEATURES, map(int, line.split()), strict=True))
        result.setdefault(d["method"], []).append(d)
    assert len(result) == 6 and all(len(v) == 7 for v in result.values())
    return result


def design(exe):
    w = weights()
    cases = []
    for seed, rate, a, b in itertools.product(
        [521, 522], [0.0, 0.04], range(3), range(3)
    ):
        case = dict(
            wires=[24, 72, 120][a],
            rank=[7, 10, 13][b],
            seed=seed,
            rate=rate,
            words=1 + (a + b) % 3,
            shape=["repeated", "scattered", "pairs"][(a + 2 * b) % 3],
        )
        d = measure(exe, case, 1)
        X = np.array([[d[i][0][k] for k in FEATURES] for i in range(5)])
        A = X[:, :5] @ w[:5]
        B = X[:, 5:] @ w[5:]
        for i, j in itertools.combinations(range(5), 2):
            if B[i] <= B[j]:
                continue
            cross = (A[j] - A[i]) / (B[i] - B[j])
            if cross < 2 or cross > 32768:
                continue
            if (A + B * cross).min() < A[i] + B[i] * cross - 1e-6:
                continue
            for mult in [0.7, 1.0, 1.4]:
                cases.append(
                    dict(
                        **case,
                        left=i,
                        right=j,
                        cross=cross,
                        mult=mult,
                        shots=round(cross * mult),
                    )
                )
    np.random.default_rng(37647).shuffle(cases)
    write("cross_matrix.csv", [dict(id=i, **row) for i, row in enumerate(cases)])


def run(old, new):
    rows = []
    with gzip.open(ROOT / "cross_raw.csv.gz", "wt", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["id", "version", "repeat", *COLS])
        for case in read("cross_matrix.csv"):
            order = [("old", old), ("new", new)]
            if int(case["id"]) % 2:
                order.reverse()
            sig = {}
            for label, exe in order:
                data = measure(exe, case, int(case["shots"]))
                for method, runs in data.items():
                    for repeat, d in enumerate(runs):
                        choice = d["choice"]
                        stamp = tuple(d[k] for k in ["payload", "digest", *FEATURES])
                        assert sig.setdefault(choice, stamp) == stamp
                        assert sig.setdefault(("method", method), choice) == choice
                        out.writerow([case["id"], label, repeat, *[d[k] for k in COLS]])

                def med(i, *keys):
                    return np.median([sum(d[k] for k in keys) for d in data[i]])

                def time(i):
                    return med(i, "source", "decision", "prep", "draw")

                def kern(i):
                    return med(i, "prep", "draw")

                pick = data[5][0]["choice"]
                best = min(range(5), key=time)
                bestk = min(range(5), key=kern)
                rows.append(
                    dict(
                        **case,
                        version=label,
                        pick=pick,
                        best=best,
                        best_kernel=bestk,
                        decision_ns=med(5, "decision"),
                        total_ns=time(5),
                        fixed_ns=time(pick),
                        best_ns=time(best),
                        grouped_ns=time(3),
                        kernel_ratio=kern(pick) / kern(bestk),
                        regret=time(pick) / time(best),
                        timed_regret=time(5) / time(best),
                        ratio=time(5) / time(3),
                    )
                )
    write("cross_results.csv", rows)
    print(
        "frozen weights SHA256",
        hashlib.sha256((ROOT / "cost_weights.csv").read_bytes()).hexdigest(),
    )


def repeat(exe):
    results = read("cross_results.csv")
    case = max(
        (r for r in results if r["version"] == "new"),
        key=lambda r: float(r["timed_regret"]),
    )
    rows = []
    for trial in range(9):
        for method, ds in measure(exe, case, int(case["shots"])).items():

            def med(*keys):
                return np.median([sum(d[k] for k in keys) for d in ds])

            x = np.array([ds[0][k] for k in FEATURES])
            w = weights()
            rows.append(
                dict(
                    id=case["id"],
                    trial=trial,
                    method=method,
                    choice=ds[0]["choice"],
                    pred_prep=x[:5] @ w[:5],
                    pred_draw=int(case["shots"]) * (x[5:] @ w[5:]),
                    prep=med("prep"),
                    draw=med("draw"),
                    total=med("source", "decision", "prep", "draw"),
                )
            )
    write("cross_repeat.csv", rows)


if __name__ == "__main__":
    {"design": design, "run": run, "repeat": repeat}[sys.argv[1]](
        *map(Path, sys.argv[2:])
    )
