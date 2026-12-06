"""Validate the browser observations and summarize paired policy timings."""

from collections import defaultdict
import csv
import gzip
import itertools
import json
from pathlib import Path
import statistics as st

ROOT = Path(__file__).parent / "latent/taguchi"


def write(name, rows):
    with open(ROOT / name, "w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cells(browser, suffix):
    with open(ROOT / "wasm_matrix.csv") as f:
        cases = {int(r["id"]): r for r in csv.DictReader(f) if r["mult"] == "1.1"}
    expected = {}
    with gzip.open(ROOT / "wasm_raw.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            expected[int(r["id"]), int(r["method"])] = (
                int(r["choice"]),
                int(r["payload"]),
                r["digest"],
            )
    blocks = []
    for run in ["_pilot", ""] if suffix == "_clean" else [suffix]:
        with gzip.open(ROOT / (browser + run + ".json.gz"), "rt") as f:
            session = json.load(f)
        assert [b["block"] for b in session] == list(range(6))
        blocks.extend(session)
    if suffix == "_clean":
        path = ROOT / "browser_exclusions.json"
        exclusions = json.loads(path.read_text())[browser] if path.exists() else {}
        ok = [
            not b["hidden"] and str(j) not in exclusions for j, b in enumerate(blocks)
        ]
        blocks = [b for j, b in enumerate(blocks) if ok[j] and ok[j ^ 1]]
    n = len(blocks)
    timed = defaultdict(dict)
    calls = 0
    for b, block in enumerate(blocks):
        assert block["isolated"] and len(block["rows"]) == 1080
        assert ("Chrome/" if browser == "chrome" else "Version/") in block["ua"]
        for i, rep, arm, copies, ms, pick, payload, digest in block["rows"]:
            assert expected[i, 5 + arm] == (pick, payload, digest)
            assert copies == (6 if cases[i]["rank"] == "9" else 2)
            assert (
                (b, rep, arm) not in timed[i]
                and payload <= int(cases[i]["kib"]) * 1024
                and ms > 0
            )
            calls += copies
            timed[i][b, rep, arm] = ms * 1000 / copies
    print(
        browser,
        "calls",
        calls,
        "ticks us",
        [round(b["tick"] * 1e3, 2) for b in blocks],
        "hidden",
        [b["hidden"] for b in blocks],
    )
    visible = [
        j for j in range(n) if not blocks[j]["hidden"] and not blocks[j ^ 1]["hidden"]
    ]
    assert visible
    assert set(timed) == set(cases)
    for i, r in cases.items():
        assert set(timed[i]) == set(itertools.product(range(n), range(5), range(2)))
        for phase, reps in [("first", [0]), ("repeat", [1, 2, 3, 4])]:
            for label, bs in [
                ("pooled", range(n)),
                ("visible", visible),
                *((str(j), [j]) for j in range(n)),
            ]:
                t = [
                    st.median([timed[i][b, rep, arm] for b in bs for rep in reps])
                    for arm in (0, 1)
                ]
                yield dict(
                    browser=browser,
                    **r,
                    block=label,
                    phase=phase,
                    original_us=t[0],
                    adjusted_us=t[1],
                    ratio=t[1] / t[0],
                )


def report(suffix):
    allrows = [r for browser in ["chrome", "safari"] for r in cells(browser, suffix)]
    write(
        "browser" + suffix + "_cells.csv",
        [r for r in allrows if r["block"] == "pooled"],
    )
    common = {
        r["native_id"] for r in allrows if r["kib"] == "16" and r["eligible"] == "1"
    }
    summaries = []
    for browser, kib, phase in itertools.product(
        ["chrome", "safari"], ["16", "128", "1024"], ["first", "repeat"]
    ):
        rows = [
            r
            for r in allrows
            if (r["browser"], r["kib"], r["phase"]) == (browser, kib, phase)
        ]
        eligible = [r for r in rows if r["eligible"] == "1"]
        groups = [
            ("eligible", eligible),
            ("common", [r for r in rows if r["native_id"] in common]),
            ("control", [r for r in rows if r["eligible"] == "0"]),
            ("all", rows),
        ]
        groups += [
            ("rank" + rank, [r for r in eligible if r["rank"] == rank])
            for rank in ("9", "12", "14")
        ]
        for group, part in groups:
            if not part:
                continue

            def saving(b):
                return 100 * (
                    1 - st.geometric_mean(r["ratio"] for r in part if r["block"] == b)
                )

            values = [
                saving(i)
                for i in sorted({r["block"] for r in part if r["block"].isdigit()})
            ]
            p = [r for r in part if r["block"] == "pooled"]
            out = dict(
                browser=browser,
                kib=kib,
                phase=phase,
                group=group,
                cells=len(p),
                faster=sum(r["ratio"] < 1 for r in p),
                saving_pct=saving("pooled"),
                visible_pct=saving("visible"),
                low_pct=min(values),
                high_pct=max(values),
                blocks=len(values),
                positive_blocks=sum(x > 0 for x in values),
                old_ms=sum(r["original_us"] for r in p) / 1000,
                new_ms=sum(r["adjusted_us"] for r in p) / 1000,
            )
            summaries.append(out)
            if group == "eligible":
                print(
                    browser,
                    kib,
                    phase,
                    len(p),
                    out["faster"],
                    *[
                        round(out[k], 2)
                        for k in (
                            "saving_pct",
                            "low_pct",
                            "high_pct",
                            "positive_blocks",
                            "old_ms",
                            "new_ms",
                        )
                    ],
                )
    write("browser" + suffix + "_summary.csv", summaries)


if __name__ == "__main__":
    report("_pilot")
    report("")
    report("_clean")
