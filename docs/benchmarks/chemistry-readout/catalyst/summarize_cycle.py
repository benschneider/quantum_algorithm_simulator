"""Validate the complete panel and report four-leg interaction shifts."""

import csv
import math
import sys
from itertools import product


def summarize(path):
    with open(path) as f:
        data = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
    assert all(math.isfinite(v) for row in data for v in row.values())
    panel = {(r["orbitals"], r["ethylene_A"], r["water_A"]): r for r in data}
    expected = {
        (n, e, w)
        for far in [12, 24]
        for n, e, w in product([4, 6], [2, far], [2.8, 3.6, far])
    }
    assert set(panel) == expected and len(data) == len(expected)
    assert max(abs(r["spin2"]) for r in data) < 1e-6
    from statistics import median

    for n in (4, 6):
        print(
            "median us",
            n,
            *(
                median(r[m + "_us"] for r in data if r["orbitals"] == n)
                for m in ("circuit", "ideal")
            ),
        )
    print("orbitals,far_A,water_A,shift_kJ_mol")
    max_error = 0.0
    for n, far, w in product([4, 6], [12, 24], [2.8, 3.6]):
        shifts = []
        for model in ("reference", "circuit", "ideal"):

            def energy(e, h):
                return panel[n, e, h][model + "_hartree"]

            shifts.append(
                2625.49964
                * (
                    (energy(2, w) - energy(far, w))
                    - (energy(2, far) - energy(far, far))
                )
            )
        max_error = max(max_error, *(abs(s - shifts[0]) for s in shifts[1:]))
        print(f"{n},{far},{w},{shifts[0]:.4f}")
    assert max_error < 1e-5
    print(f"Largest shift error in kJ/mol {max_error:.2g}")
    for key in ("energy_error", "l2", "residual"):
        print(
            key,
            *(
                f"{max(r[label + '_' + key] for r in data):.3g}"
                for label in ("circuit", "ideal")
            ),
        )


if __name__ == "__main__":
    summarize(sys.argv[1])
