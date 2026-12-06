"""Validate incremental sector panel coverage and report medians."""

from itertools import product
from statistics import median
from summarize_convergence import read

seeds = ("311", "312", "313")
ranks = ("12", "17", "18")
positions = ("0", "96", "192")
modes = ("static", "dynamic", "reserved")


def checks():
    small = (("8", "0", "0"), ("8", "0", "5"), ("12", "4", "7"), ("12", "5", "12"))
    big = [("18", r, "18") for r in ranks]
    panel = {(*cfg, p, s) for cfg, p, s in product(small, ("0", "16", "32"), seeds)} | {
        (*cfg, p, s) for cfg, p, s in product(big, positions, seeds)
    }
    rows = read(
        "dynamic_checks.csv", ("width", "rank", "final", "position", "seed"), panel
    )
    for r in rows:
        big = r["width"] == "18"
        assert int(r["steps"]) == int(r["final"]) + (192 if big else 32) + 12
        assert int(r["states_checked"]) == (1 if big else int(r["steps"]))
        assert float(r["max_error"]) < 1e-12
    print(
        "states per mode",
        sum(int(x["states_checked"]) for x in rows),
        "max L2",
        max(float(x["max_error"]) for x in rows),
    )


def timings():
    rows = read(
        "dynamic.csv",
        ("rank", "position", "seed", "rep", "mode"),
        set(product(ranks, positions, seeds, ("0", "1", "2"), modes)),
    )
    for x in rows:
        r, p = int(x["rank"]), int(x["position"])
        static = x["mode"] == "static"
        assert int(x["prefix_rank"]) == (18 if static else r)
        assert int(x["final_rank"]) == 18
        expected = (
            (222 << 18)
            if static
            else (2**19 - 2) + p * (1 << r) + (204 - p) * (1 << 18)
        )
        assert int(x["entries"]) == expected
        assert float(x["prefix_s"]) <= float(x["total_s"])
    print("rank position mode total_ms prefix_MiB final_MiB sample_ms")
    for rank, pos, m in product(ranks, positions, modes):
        group = [
            x for x in rows if (x["rank"], x["position"], x["mode"]) == (rank, pos, m)
        ]
        print(
            rank,
            pos,
            m,
            *(
                round(
                    median(float(x[col]) for x in group)
                    * (1000 if col.endswith("_s") else 1),
                    2,
                )
                for col in ("total_s", "prefix_MiB", "final_MiB", "sample_s")
            ),
        )


if __name__ == "__main__":
    checks()
    timings()
