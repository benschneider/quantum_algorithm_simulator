"""Count fixed-Ms C2v determinant sectors without allocating CI vectors."""

import csv
import sys
from math import comb
from pathlib import Path

from manganese_extent import setup


def sector(labels, na, nb, symmetry):
    count = [[0] * 4 for _ in range(max(na, nb) + 1)]
    count[0][0] = 1
    for label in labels:
        ir = {"A1": 0, "A2": 1, "B1": 2, "B2": 3}[label]
        for k in reversed(range(1, len(count))):
            for i in range(4):
                count[k][i] += count[k - 1][ir ^ i]
    assert sum(count[na]) == comb(len(labels), na)
    assert sum(count[nb]) == comb(len(labels), nb)
    return sum(count[na][i] * count[nb][i ^ symmetry] for i in range(4))


def main(folder):
    import numpy as np

    basis = "def2-tzvpd"
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "model",
            "orbitals",
            "state",
            "alpha",
            "beta",
            "determinants",
            "one_vector_GiB",
            "48_vectors_GiB",
        ]
    )
    with np.load(folder / f"val-{basis}.npz") as z:
        full = [s[-2:] for s in z["labels"]]
    for k in [*range(10, 21), 23, len(full)]:
        if k == len(full):
            labels = full
        else:
            _, labels, _ = setup(folder, basis, k, "anion")
        for name, sym in [("anion", 3), ("B1", 2), ("B2", 3)]:
            na, nb = (23, 19) if k >= 23 else (10, 6)
            na -= int(name != "anion")
            n = sector(labels, na, nb, sym)
            out.writerow(
                [
                    "all electrons" if k >= 23 else "valence",
                    k,
                    name,
                    na,
                    nb,
                    n,
                    8 * n / 2**30,
                    48 * 8 * n / 2**30,
                ]
            )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
