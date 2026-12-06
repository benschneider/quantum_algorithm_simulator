"""Taguchi L9 lookup tuning, with independent workload and seed confirmation."""

from pathlib import Path
import sys

import numpy as np

from taguchi import GRID, read, write
from taguchi_model import predict
from joint import physical
from joint_sampling import sample

BITS = [3, 5, 8]
KIB = [4, 64, 1024]
WORK = [0, 32, 512]
BASE = ["scalar", "grouped", "combined"]


def design():
    rng = np.random.default_rng(37636)
    rows = []
    for phase, seeds in [("screen", [111, 112]), ("confirm", [311, 312])]:
        methods = [
            "".join(map(str, v))
            for v in GRID(3)
            if phase == "confirm" or v[2] == (v[0] + v[1]) % 3
        ] + BASE
        for seed in seeds:
            blocks = []
            for shift in range(1 if phase == "screen" else 2):
                for a in range(3):
                    for b in range(3):
                        blocks.append(
                            (
                                shift,
                                [16, 48, 128][a],
                                [6, 10, 14][b],
                                [32, 512, 8192][(a + b + shift) % 3],
                                ["repeated", "scattered", "pairs"][
                                    (a + 2 * b + shift) % 3
                                ],
                            )
                        )
            rng.shuffle(blocks)
            for shift, n, r, count, shape in blocks:
                for repeat in range(3):
                    for method in rng.permutation(methods):
                        bits, kib, work = decode(method, count)
                        rows.append(
                            dict(
                                id=len(rows),
                                phase=phase,
                                seed=seed,
                                shift=shift,
                                wires=n,
                                rank=r,
                                shots=count,
                                shape=shape,
                                repeat=repeat,
                                method=method,
                                bits=bits,
                                kib=kib,
                                work=work,
                            )
                        )
    write("sampling_matrix.csv", rows)


def decode(method, count):
    if method == "scalar":
        return 0, 0, 0
    if method == "grouped":
        return 8, 1024, 0
    if method == "combined":
        return 8, 1024, 1 << 26
    i, j, k = map(int, method)
    return BITS[i], KIB[j], WORK[k] * count


def fixture(n, r, shape, seed):
    rng = np.random.default_rng([37637, seed, n, r])
    masks = [1 << i for i in range(r)]
    extra = rng.integers(1, 1 << r, n - r)
    if shape == "repeated":
        extra = 1 << rng.integers(0, r, n - r)
    masks.extend(map(int, extra))
    g = [f"R {i} 1 Y{i}" for i in range(n)]
    if shape == "pairs":
        for i in range(0, n, 2):
            g.append(f"R {len(g)} 1 Z{i} Y{i + 1}")
    params = rng.uniform(-1.4, 1.4, len(g))
    g.extend(f"C {i} {j}" for i in range(r, n) for j in range(r) if masks[i] >> j & 1)
    return n, g, [[i] for i in range(r)], params, 0.01


def check(exe, old):
    worst = 0.0
    for shape in ["repeated", "scattered", "pairs"]:
        args = fixture(16, 6, shape, 401)
        ref = physical(*args)
        count = 32768
        for bits in BITS:
            for work in [0, 1 << 26]:
                _, _, raw = sample(
                    exe, *args, count, f"uniform_tune_{bits}_{work}_raw", 4096
                )
                hist = np.bincount(list(map(int, raw)), minlength=len(ref)) / count
                frac = max(
                    abs(hist - ref)
                    / (np.sqrt(48 * ref * (1 - ref) / count) + 16 / count)
                )
                assert frac < 1
                worst = max(worst, frac)
        for n, r in [(16, 6), (128, 14)]:
            args = fixture(n, r, shape, 401)
            for limit in [0, 4096, 1 << 20]:
                for mode in ["uniform_raw", "uniform_output_raw"]:
                    assert (
                        sample(old, *args, 1024, mode, limit)[2]
                        == sample(exe, *args, 1024, mode, limit)[2]
                    )
    print("max band fraction", worst)


def execute(exe, phase):
    results = []
    cases = {}
    digests = {}
    for row in read("sampling_matrix.csv"):
        if row["phase"] != phase:
            continue
        n, r, seed, count = map(
            int, [row[k] for k in ["wires", "rank", "seed", "shots"]]
        )
        case = (n, r, row["shape"], seed)
        if case not in cases:
            cases[case] = fixture(*case)
        bits, kib, work = decode(row["method"], count)
        report = f"uniform_tune_{bits}_{work}"
        v, rss, lines = sample(exe, *cases[case], count, report, kib * 1024)
        key = case + (count, bits, kib, work)
        assert digests.setdefault(key, v[-1]) == v[-1]
        factors, largest, _, _, payload = map(int, lines[0].split())
        assert payload <= kib * 1024
        results.append(
            dict(
                row,
                build_ns=v[0],
                prep_ns=v[1],
                draw_ns=v[2],
                digest=v[3],
                rss=rss,
                payload=payload,
                factors=factors,
                largest=largest,
            )
        )
    write(f"sampling_{phase}.csv", results)


def metrics(phase):
    rows = read(f"sampling_{phase}.csv")
    matrix = [r for r in read("sampling_matrix.csv") if r["phase"] == phase]
    assert len(rows) == len(matrix) and all(
        all(row[k] == v for k, v in plan.items()) for row, plan in zip(rows, matrix)
    )
    groups = {}
    for r in rows:
        case = tuple(r[k] for k in ["shift", "seed", "wires", "rank", "shots", "shape"])
        y = float(r["prep_ns"]) + float(r["draw_ns"])
        groups.setdefault(case, {}).setdefault(r["method"], []).append(
            [y, y + float(r["build_ns"]), float(r["rss"]), float(r["payload"])]
        )
    return {
        k: {m: np.median(a, axis=0) for m, a in d.items()} for k, d in groups.items()
    }


def score(cases):
    names = next(iter(cases.values()))
    return {
        m: -10
        * np.log10(np.mean([(d[m][0] / d["grouped"][0]) ** 2 for d in cases.values()]))
        for m in names
    }


def forecast():
    cases = metrics("screen")
    rows = []
    for shots in ["all", "32", "512", "8192"]:
        y = score({k: d for k, d in cases.items() if shots == "all" or k[4] == shots})
        data = {tuple(map(int, k)): v for k, v in y.items() if k not in BASE}
        pred = {
            "".join(map(str, k)): v
            for k, v in predict("sampling", data, "levels").items()
        }
        pred.update({k: y[k] for k in BASE})
        pick = max(pred, key=pred.get)
        rows.extend(
            dict(shots=shots, method=k, pred_db=v, picked=int(k == pick))
            for k, v in pred.items()
        )
        print(shots, "screen choice", pick, flush=True)
    write("sampling_forecast.csv", rows)


def assess():
    cases = metrics("confirm")
    picks = {
        r["shots"]: r["method"]
        for r in read("sampling_forecast.csv")
        if r["picked"] == "1"
    }
    pick = picks["all"]
    check = []
    for k, d in cases.items():
        best = min(d, key=lambda m: d[m][0])
        selected = picks[k[4]]
        d["by_shots"] = d[selected]
        check.append(
            dict(
                zip(
                    [
                        "shift",
                        "seed",
                        "wires",
                        "rank",
                        "shots",
                        "shape",
                        "best",
                        "selected",
                        "selected_us",
                        "grouped_us",
                        "best_us",
                        "ratio",
                        "regret",
                    ],
                    [
                        *k,
                        best,
                        selected,
                        d[selected][0] / 1000,
                        d["grouped"][0] / 1000,
                        d[best][0] / 1000,
                        d[selected][0] / d["grouped"][0],
                        d[selected][0] / d[best][0],
                    ],
                )
            )
        )
    write("sampling_cases.csv", check)
    results = []
    for shift in ["all", "0", "1"]:
        sub = {k: v for k, v in cases.items() if shift == "all" or k[0] == shift}
        y = score(sub)
        print(shift, "best", max(y, key=y.get), "predicted", pick, flush=True)
        for m in sorted(y):
            p = np.array([d[m] for d in sub.values()])
            ratios = p[:, :2] / np.array([d["grouped"][:2] for d in sub.values()])
            results.append(
                dict(
                    shift=shift,
                    method=m,
                    score_db=y[m],
                    rms_ratio=10 ** (-y[m] / 20),
                    geomean_ratio=np.exp(np.log(ratios[:, 0]).mean()),
                    worst_ratio=ratios[:, 0].max(),
                    total_geomean_ratio=np.exp(np.log(ratios[:, 1]).mean()),
                    max_rss=p[:, 2].max(),
                    max_payload=p[:, 3].max(),
                )
            )
    write("sampling_results.csv", results)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd in ("screen", "confirm"):
        execute(Path(sys.argv[2]).resolve(), cmd)
    elif cmd == "check":
        check(*map(Path, sys.argv[2:]))
    else:
        dict(design=design, forecast=forecast, assess=assess)[cmd]()
