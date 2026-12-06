import csv
from itertools import product
from statistics import median


def report(path):
    widths = ("12", "16", "20")
    families = ("medium", "full", "mixed")
    versions = ("old", "new")

    def batches(w):
        return ("256", str(min(1 << int(w), 65536)))

    expected = {
        (w, s, f, n, r, v)
        for w, s, f, r, v in product(
            widths, ("921", "922"), families, ("0", "1", "2"), versions
        )
        for n in batches(w)
    }
    keys = ("width", "seed", "family", "batch", "rep", "version")
    with open(path) as f:
        rows = list(csv.DictReader(f))
    assert (
        len(rows) == len(expected)
        and {tuple(x[k] for k in keys) for x in rows} == expected
    )
    for row in rows:
        assert (
            0
            <= float(row["max_error"])
            < (1e-12 if row["route"] == "TerminalMonomial" else 1e-6)
        )
        assert float(row["ms"]) > 0 and float(row["peak_MiB"]) > 0
    for w, f in product(widths, families):
        counts = []
        for n in batches(w):
            a, b = [
                median(
                    float(x["ms"])
                    for x in rows
                    if (x["width"], x["family"], x["batch"], x["version"])
                    == (w, f, n, v)
                )
                for v in versions
            ]
            counts.append(f"{a:.3f}/{b:.3f} ({a / b:.2f}x)")
        print(w, f, *counts)


if __name__ == "__main__":
    report("monomial_transfer.csv")
