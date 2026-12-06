"""Validate and summarize the portable sampling transfer experiment."""

from collections import defaultdict
import csv
import gzip
import itertools
import numpy as np
from taguchi_map import ROOT, FEATURES, weights
from taguchi_map_report import gm, write
from taguchi_map_transfer import SCALE


def read(name):
    with open(ROOT / name) as f:
        return list(csv.DictReader(f))


def raw(name):
    with gzip.open(ROOT / name, "rt") as f:
        yield from csv.DictReader(f)


def cells():
    native = {r["id"]: r for r in read("map_transfer_matrix.csv")}
    stamps = {
        (r["id"], r["choice"]): int(r["digest"]) for r in raw("map_transfer_raw.csv.gz")
    }
    matrix = read("wasm_matrix.csv")
    assert len(matrix) == len({(r["native_id"], r["kib"]) for r in matrix}) == 432
    data = defaultdict(lambda: defaultdict(list))
    for r in raw("wasm_raw.csv.gz"):
        data[r["id"]][int(r["method"])].append({k: int(v) for k, v in r.items()})
    assert len(data) == len(matrix)
    w = weights()
    compared = matched = 0
    for row in matrix:
        methods = data[row["id"]]
        n = 4 + int(row["eligible"])
        assert set(methods) == set(range(n)) | {5, 6}
        for v in methods.values():
            assert [(r["block"], r["rep"]) for r in v] == list(
                itertools.product(range(3), range(7))
            )
            assert len({r["choice"] for r in v}) == 1
            for r in v:
                assert r["payload"] <= 1024 * int(row["kib"])
                fixed = methods[r["choice"]][0]
                assert all(r[k] == fixed[k] for k in ["digest", "payload", *FEATURES])
        if row["kib"] == "1024":
            assert row["shots"] == native[row["native_id"]]["shots"]
            for i in range(n):
                compared += 1
                matched += methods[i][0]["digest"] == stamps[row["native_id"], str(i)]
        x = np.array([[methods[i][0][k] for k in FEATURES] for i in range(n)])
        setup = x[:, :5] @ w[:5]
        draw = int(row["shots"]) * (x[:, 5:] @ w[5:])
        for block in ["pooled", 0, 1, 2]:

            def med(i, *keys):
                return np.median(
                    [
                        sum(r[k] for k in keys)
                        for r in methods[i]
                        if block == "pooled" or r["block"] == block
                    ]
                )

            t = {i: med(i, "source", "decision", "prep", "draw") for i in methods}
            best = min(range(n), key=t.get)
            out = dict(row, block=block, best=best, best_us=t[best] / 1e3)
            for i, label, scale in [(5, "old", 1.0), (6, "new", SCALE)]:
                score = setup + draw
                if n == 5:
                    score[4] += (scale - 1) * setup[4]
                pick = methods[i][0]["choice"]
                assert np.isclose(score[pick], min(score), rtol=1e-12)
                out.update(
                    {
                        label + "_pick": pick,
                        label + "_us": t[i] / 1e3,
                        label + "_decision_us": med(i, "decision") / 1e3,
                        label + "_ratio": t[i] / t[best],
                        label + "_fixed": t[pick] / t[best],
                    }
                )
            out["setup_ratio"] = med(4, "prep") / setup[4] if n == 5 else ""
            # Compare the time saved drawing shots with the extra setup actually paid.
            alt = int((setup + draw)[:4].argmin())
            out["alt"] = alt
            out["extra_setup_ratio"] = (
                (med(4, "prep") - med(alt, "prep")) / (setup[4] - setup[alt])
                if n == 5
                else ""
            )
            out["draw_saving_ratio"] = (
                (med(alt, "draw") - med(4, "draw")) / (draw[alt] - draw[4])
                if n == 5
                else ""
            )
            if n == 4:
                assert out["old_pick"] == out["new_pick"]
            yield out
    assert matched == compared == 720
    print("native fixed digests", matched, compared)


def report():
    rows = list(cells())
    write("wasm_cells.csv", [r for r in rows if r["block"] == "pooled"])
    summary = []
    for kib in ["16", "128", "1024"]:
        for block in ["pooled", 0, 1, 2]:
            sub = [r for r in rows if r["kib"] == kib and r["block"] == block]
            eligible = [r for r in sub if r["eligible"] == "1"]
            groups = [
                ("all", sub),
                ("eligible", eligible),
                ("ineligible", [r for r in sub if r["eligible"] == "0"]),
                ("changed", [r for r in sub if r["old_pick"] != r["new_pick"]]),
            ]
            groups += [
                (m, [r for r in eligible if r["mult"] == m])
                for m in ("0.6", "1.1", "1.4", "2.0")
            ]
            groups += [
                (
                    "near_rank_" + rank,
                    [r for r in eligible if r["rank"] == rank and r["mult"] == "1.1"],
                )
                for rank in ("9", "12", "14")
            ]
            common = {
                r["native_id"]
                for r in rows
                if r["kib"] == "16" and r["eligible"] == "1" and r["mult"] == "1.1"
            }
            groups.append(
                ("near_common", [r for r in eligible if r["native_id"] in common])
            )
            for group, v in groups:
                if not v:
                    continue
                d = dict(
                    kib=kib,
                    block=block,
                    group=group,
                    cells=len(v),
                    faster=sum(r["new_us"] < r["old_us"] for r in v),
                    combined_best=sum(r["best"] == 4 for r in v),
                )
                for label in ("old", "new"):
                    ratios = [r[label + "_ratio"] for r in v]
                    d.update(
                        {
                            label + "_ms": sum(r[label + "_us"] for r in v) / 1e3,
                            label + "_gm": gm(ratios),
                            label + "_p95": np.percentile(ratios, 95),
                            label + "_misses": sum(x > 1.1 for x in ratios),
                            label + "_fixed_gm": gm([r[label + "_fixed"] for r in v]),
                        }
                    )
                summary.append(d)
                if block == "pooled" and group in ("all", "eligible", "changed"):
                    print(
                        kib,
                        group,
                        len(v),
                        d["faster"],
                        d["combined_best"],
                        *[
                            round(d[k], 3)
                            for k in [
                                "old_ms",
                                "new_ms",
                                "old_gm",
                                "new_gm",
                                "old_p95",
                                "new_p95",
                                "old_misses",
                                "new_misses",
                            ]
                        ],
                    )
    write("wasm_summary.csv", summary)


if __name__ == "__main__":
    report()
