"""Check matrix completeness and the number of post-prefix internal bits."""

from itertools import product
from pathlib import Path
from functools import lru_cache
from crossover import design, generate, islands
from summarize_crossover import cells


def expected(panel):
    if panel in ("edge", "boundary", "legacy"):
        seeds = (1261, 1262, 1263) if panel == "edge" else (1141, 1142, 1143)
        if panel == "legacy":
            seeds = (1101, 1102, 1103)
        return {
            (w, s, "full-spread-4", 192, 1 << w, (1 << (w - 3)) + delta, order)
            for w, s, delta, order in product(
                (12, 16), seeds, (-1, 0, 1), ("early", "late", "random")
            )
        }
    circuits, ratios = design(panel)
    return {
        (w, s, f"full-{order}-{m}", d, n, n, "unique")
        for w, s, d, order, m in circuits
        for r in ratios
        if (n := int(r * (1 << (w - m)))) <= min(1 << w, 65536)
    }


@lru_cache(None)
def paths(w, s, f, d):
    order = f.split("-")[1]
    gates = (
        islands(w, s, order)
        if order in ("islands", "bridge", "cancel")
        else generate(w, f, s, d)
    )
    start = next(i for i, (_, q, _) in enumerate(gates) if len(q) > 1)
    return 1 << sum(g in ("H", "Rx", "Ry", "CCNOT") for g, _, _ in gates[start:])


if __name__ == "__main__":
    for prefix in ("crossover", "visits", "model", "conservative"):
        for file in sorted(Path(".").glob(prefix + "_*.csv")):
            panel = file.stem.split("_")[-1]
            if panel not in (
                "screen",
                "holdout",
                "stress",
                "boundary",
                "edge",
                "final",
            ):
                continue
            data = list(cells(file))
            assert {k for k, *_ in data} == expected(
                "legacy" if file.name == "crossover_boundary.csv" else panel
            ), file
            for k, x, *_ in data:
                assert x["paths"] == paths(*k[:4])
            print(file, len(data))
