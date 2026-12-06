"""Validate probe and spin-ring coverage and summarize detection, time and RSS."""

from itertools import product
from statistics import median
from summarize_convergence import read, seeds


def probes():
    families = (
        "flat",
        "broad",
        "shallow",
        "ground",
        "degenerate",
        "outliers",
        "blind",
        "border",
        "tiny",
        "zero",
    )
    budgets = ("2", "8", "16", "32", "64")
    modes = ("stored", "local", "pivot", "single", "low8", "ends8", "low16", "ends16")
    keys = ("n", "seed", "family", "budget", "method")
    r = read(
        "streaming.csv",
        keys,
        set(product(("128", "512"), seeds, families, budgets, modes)),
    )
    stored = {}
    for x in r:
        energy = float(x["energy"])
        assert float(x["exact"]) - 1e-12 <= energy <= 0
        assert energy == 0 or energy < -1e-10
        assert int(x["products"]) <= int(x["budget"]) + 2
        if x["family"] in ("ground", "degenerate", "zero", "blind", "border"):
            assert energy == 0
        if x["method"] == "stored":
            stored[tuple(x[k] for k in keys[:-1])] = energy
    worst = 0.0
    for x in r:
        if x["method"] == "single":
            baseline = stored[tuple(x[k] for k in keys[:-1])]
            candidate = float(x["energy"])
            assert (baseline < 0) == (candidate < 0)
            worst = max(worst, abs(baseline - candidate))
    print("single vs stored max difference", worst)
    for mode in modes:
        counts = []
        for family, budget in [
            ("shallow", "32"),
            ("outliers", "32"),
            ("outliers", "64"),
            ("tiny", "64"),
        ]:
            counts.append(
                sum(
                    float(x["energy"]) < 0
                    for x in r
                    if (x["family"], x["budget"], x["method"]) == (family, budget, mode)
                )
            )
        print(mode, *counts)


def spin():
    modes = ("stored", "single", "local", "low16", "ends16")
    kinds = ("uniform", "random")
    rows = read(
        "spin_search.csv",
        ("rep", "kind", "method"),
        set(product(("0", "1", "2"), kinds, modes)),
    )
    for x in rows:
        assert x["width"] == "18" and x["budget"] == "64" and int(x["calls"]) <= 64
        assert float(x["error"]) >= -1e-10 and float(x["state_error"]) < 1e-12
    print("kind method seconds peak_search_MiB energy_error residual")
    for kind, method in product(kinds, modes):
        g = [r for r in rows if r["kind"] == kind and r["method"] == method]
        print(
            kind,
            method,
            *(
                f"{median(abs(float(r[k])) for r in g):.4g}"
                for k in ("seconds", "search_MiB", "error", "residual")
            ),
        )


if __name__ == "__main__":
    probes()
    spin()


def matched():
    modes = ("stored", "single", "low16", "ends16")
    kinds = ("uniform", "random")
    rows = read(
        "spin_matched.csv",
        ("rep", "kind", "method"),
        set(product(("0", "1", "2"), kinds, modes)),
    )
    for x in rows:
        assert x["width"] == "18" and x["budget"] == "128" and int(x["calls"]) <= 128
        assert (
            abs(float(x["error"])) < 1e-10
            and float(x["state_error"]) < 1e-12
            and float(x["residual"]) <= 1e-8
        )
    print("kind method calls seconds peak_search_MiB energy_error residual")
    for kind, method in product(kinds, modes):
        g = [r for r in rows if r["kind"] == kind and r["method"] == method]
        print(
            kind,
            method,
            *(
                f"{median(abs(float(r[k])) for r in g):.4g}"
                for k in ("calls", "seconds", "search_MiB", "error", "residual")
            ),
        )


if __name__ == "__main__":
    matched()
