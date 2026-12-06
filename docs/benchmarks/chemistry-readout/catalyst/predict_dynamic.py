"""Check whether summed prefix sizes predict runtime on a held-out seed."""

import csv
from itertools import product
from statistics import linear_regression, median

from summarize_dynamic import ranks, positions, seeds, modes


def run():
    with open("dynamic.csv") as f:
        rows = list(csv.DictReader(f))
    samples = []
    for rank, pos, seed, mode in product(ranks, positions, seeds, modes):
        g = [
            x
            for x in rows
            if (x["rank"], x["position"], x["seed"], x["mode"])
            == (rank, pos, seed, mode)
        ]
        assert len(g) == 3
        work = int(g[0]["entries"]) / 1e6
        ms = median(float(x["total_s"]) * 1000 for x in g)
        samples.append((seed, mode, work, ms))
    # Fit the reserved mode alone, then test other modes as well.
    train = [
        (work, ms)
        for seed, mode, work, ms in samples
        if seed != "313" and mode == "reserved"
    ]
    slope, offset = linear_regression(*zip(*train))
    print("ns/entry", slope, "offset ms", offset)
    for m in modes:
        err = [
            abs((offset + slope * work) / ms - 1)
            for seed, mode, work, ms in samples
            if seed == "313" and mode == m
        ]
        print(m, "median, max absolute fractional error", median(err), max(err))


if __name__ == "__main__":
    run()


def transfer():
    from summarize_convergence import read

    widths = ("16", "18", "20", "22")
    placements = ("middle", "late")
    r = read(
        "dynamic_transfer.csv",
        ("width", "when", "rep"),
        set(product(widths, placements, ("0", "1", "2"))),
    )
    for w, p in product(widths, placements):
        g = [row for row in r if (row["width"], row["when"]) == (w, p)]
        assert all(
            row["seed"] == "911"
            and int(row["prefix_rank"]) == int(w) - 6
            and row["final_rank"] == w
            for row in g
        )
        ms = median(float(row["total_s"]) * 1e3 for row in g)
        expected = float(g[0]["predicted_ms"])
        print(
            w, p, f"{expected:.2f}", f"{ms:.2f}", f"{(expected / ms - 1) * 100:+.1f}%"
        )


if __name__ == "__main__":
    transfer()
