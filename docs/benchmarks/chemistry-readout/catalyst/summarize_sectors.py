"""Check sector benchmarks and report paired medians."""

from itertools import product
from statistics import median
from summarize_convergence import read, seeds


def spin():
    ranks = dict(uniform=17, random=17, split=15, broken=18)
    solvers = ("single", "low16")
    modes = ("full", "sector")
    rows = read(
        "sectors.csv",
        ("kind", "solver", "mode", "rep"),
        set(product(ranks, solvers, modes, ("0", "1", "2"))),
    )
    for r in rows:
        assert int(r["rank"]) == (18 if r["mode"] == "full" else ranks[r["kind"]])
        assert float(r["residual"]) <= 1e-8 and float(r["state_error"]) < 1e-12
        if r["reference"]:
            assert abs(float(r["energy"]) - float(r["reference"])) < 1e-10
    for k, s in product(ranks, solvers):
        g = [x for x in rows if (x["kind"], x["solver"]) == (k, s)]
        assert len({x["calls"] for x in g}) == 1
        energies = [float(x["energy"]) for x in g]
        assert max(energies) - min(energies) < 1e-10
        print(
            k,
            s,
            g[0]["calls"],
            *(
                round(median(float(x[col]) for x in g if x["mode"] == m), 4)
                for col in ("total_s", "search_MiB")
                for m in modes
            ),
        )


def rotations():
    groups = (("8", "0"), ("8", "1"), ("8", "8"), ("12", "5"), ("16", "7"))
    rows = read(
        "sector_qulacs.csv",
        ("width", "rank", "seed"),
        {(*g, s) for g, s in product(groups, seeds)},
    )
    assert all(
        x["rotations"] == "64" and float(x["max_state_error"]) < 1e-12 for x in rows
    )
    print("Qulacs max L2", max(float(x["max_state_error"]) for x in rows))


if __name__ == "__main__":
    spin()
    rotations()
