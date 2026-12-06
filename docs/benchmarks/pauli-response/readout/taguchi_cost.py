"""Fit additive sampling costs and validate the native decision on fresh L9 arrays."""

from pathlib import Path
import sys

import numpy as np
from scipy.optimize import nnls
from joint_sampling import sample
from taguchi import read, write
from taguchi_sampling import fixture

COLS = "method choice source decision prep draw digest payload".split()
FEATURES = "packed bins tables work combined_sources intercept draw_tables scalar extra_bits flips".split()


def design():
    rng = np.random.default_rng(37642)
    rows = []
    for phase in ["screen", "confirm"]:
        held = phase == "confirm"
        block = []
        for seed in [421, 422, 423] if held else [121, 122, 123]:
            for shift in range(2 if held else 1):
                for a in range(3):
                    for b in range(3):
                        n = ([24, 72, 144] if held else [16, 48, 128])[a]
                        r = ([7, 11, 15] if held else [6, 10, 14])[b]
                        shots = ([96, 1536, 24576] if held else [32, 512, 8192])[
                            (a + b + shift) % 3
                        ]
                        shape = ["repeated", "scattered", "pairs"][
                            (a + 2 * b + shift) % 3
                        ]
                        for kib in [16, 1024] if held else [4, 1024]:
                            block.append(
                                dict(
                                    phase=phase,
                                    seed=seed,
                                    shift=shift,
                                    wires=n,
                                    rank=r,
                                    shots=shots,
                                    shape=shape,
                                    kib=kib,
                                )
                            )
        rng.shuffle(block)
        rows.extend(block)
    write("cost_matrix.csv", [dict(id=i, **row) for i, row in enumerate(rows)])


def run(exe, phase):
    report = "uniform_cost"
    if phase == "confirm":
        report += "," + ",".join(r["ns"] for r in read("cost_weights.csv"))
    rows = []
    for case in read("cost_matrix.csv"):
        if case["phase"] != phase:
            continue
        n, r, seed, shots, kib = map(
            int, [case[k] for k in ["wires", "rank", "seed", "shots", "kib"]]
        )
        args = fixture(n, r, case["shape"], seed)
        build, rss, lines = sample(exe, *args, shots, report, 1024 * kib)
        expected = {}
        counts = {}
        for line in lines:
            d = dict(zip(COLS + FEATURES, map(int, line.split()), strict=True))
            assert expected.setdefault(d["choice"], d["digest"]) == d["digest"]
            assert d["payload"] <= 1024 * kib
            rep = counts.get(d["method"], 0)
            rows.append(
                dict(id=case["id"], repeat=rep, build=build[0], shared_rss=rss, **d)
            )
            counts[d["method"]] = rep + 1
        assert all(v == 7 for v in counts.values())
    write(f"cost_{phase}.csv", rows)


def grouped(phase):
    raw = {}
    for row in read(f"cost_{phase}.csv"):
        raw.setdefault(row["id"], {}).setdefault(int(row["method"]), []).append(row)
    for case in read("cost_matrix.csv"):
        if case["phase"] != phase:
            continue
        data = {}
        for i, rows in raw[case["id"]].items():

            def med(*keys):
                return np.median([sum(int(r[k]) for k in keys) for r in rows])

            data[i] = dict(
                x=np.array([int(rows[0][k]) for k in FEATURES]),
                prep=med("prep"),
                draw=med("draw"),
                decision=med("decision"),
                time=med("decision", "prep", "draw"),
                total=med("source", "decision", "prep", "draw"),
                plan=med("build", "source", "decision", "prep", "draw"),
                choice=int(rows[0]["choice"]),
                payload=int(rows[0]["payload"]),
            )
        yield case, data


def train():
    X = []
    prep = []
    draw = []
    for case, data in grouped("screen"):
        for d in data.values():
            X.append(d["x"])
            prep.append(d["prep"])
            draw.append(d["draw"] / int(case["shots"]))
    X = np.array(X)

    def fit(x, y, floor):
        y = np.array(y)
        weights = 1 / np.maximum(y, floor)
        return nnls(x * weights[:, None], y * weights)[0]

    w = np.r_[fit(X[:, :5], prep, 500), fit(X[:, 5:], draw, 10)]
    write("cost_weights.csv", [dict(feature=f, ns=v) for f, v in zip(FEATURES, w)])


def assess():
    rows = []
    weights = np.array([float(d["ns"]) for d in read("cost_weights.csv")])
    for case, data in grouped("confirm"):
        auto = data.pop(5)
        count = int(case["shots"])
        costs = {
            i: d["x"][:5] @ weights[:5] + count * (d["x"][5:] @ weights[5:])
            for i, d in data.items()
        }
        assert costs[auto["choice"]] <= min(costs.values()) + 1e-6
        best = min(data, key=lambda i: data[i]["total"])
        # Nearest previous shot level in log space.
        work = {96: 0, 1536: 512, 24576: 32}[count] * count
        old = (
            4
            if 4 in data and data[4]["x"][3] <= work
            else {96: 0, 1536: 2, 24576: 3}[count]
        )
        for name, d in [
            ("auto", auto),
            ("grouped", data[3]),
            ("old", data[old]),
            ("best", data[best]),
            ("selected", data[auto["choice"]]),
        ]:
            rows.append(
                dict(
                    **case,
                    policy=name,
                    choice=d["choice"],
                    best=best,
                    decision_ns=d["decision"],
                    time_ns=d["total"],
                    payload=d["payload"],
                    ratio=d["total"] / data[3]["total"],
                    plan_ratio=d["plan"] / data[3]["plan"],
                    regret=d["total"] / data[best]["total"],
                )
            )
    write("cost_results.csv", rows)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd in ("screen", "confirm"):
        run(Path(sys.argv[2]).resolve(), cmd)
    else:
        dict(design=design, train=train, assess=assess)[cmd]()
