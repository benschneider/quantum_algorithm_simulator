"""Print per-route medians; requires completed trials.csv."""

import csv
import statistics
from pathlib import Path

from run import WIDTHS, DEPTHS, ROUTES

here = Path(__file__).resolve().parent
with (here / "trials.csv").open() as f:
    rows = list(csv.DictReader(f))
assert len(rows) == len(WIDTHS) * len(DEPTHS) * len(ROUTES) * 3
with (here / "medians.csv").open("w") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(
        [
            "qubits",
            "rounds",
            "gates",
            "route",
            "backend",
            "largest_final_group",
            "evolution_ms",
            "readout_ms",
            "total_ms",
            "peak_mib",
        ]
    )
    for n in WIDTHS:
        for d in DEPTHS:
            for route in ROUTES:
                selected = [
                    r
                    for r in rows
                    if (r["width"], r["rounds"], r["route"]) == (str(n), str(d), route)
                ]
                assert {r["trial"] for r in selected} == {"1", "2", "3"} and len(
                    selected
                ) == 3

                def fixed(col):
                    [v] = {r[col] for r in selected}
                    return v

                w.writerow(
                    [
                        n,
                        d,
                        fixed("gates"),
                        route,
                        fixed("backend"),
                        fixed("largest_final_group"),
                        *(
                            f"{statistics.median(float(r[k]) for r in selected):.6f}"
                            for k in [
                                "evolution_ms",
                                "readout_ms",
                                "total_ms",
                                "peak_mib",
                            ]
                        ),
                    ]
                )
