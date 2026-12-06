import csv
import sys
from statistics import median
from collections import defaultdict
from itertools import product


def summarize(path):
    cells = defaultdict(list)
    errors = []
    groups = defaultdict(lambda: defaultdict(list))
    with open(path) as f:
        rows = list(csv.DictReader(f))
    screen = "screen" in path
    families = (
        ["late", "mixed", "full"]
        + [
            f"{p}-{o}-{n}"
            for p, o, n in product(
                ["small", "full"], ["tail", "spread"], [1, 4, 6, 8, 16]
            )
        ]
        if screen
        else ["late", "small-spread-8", "full-spread-4", "mixed"]
    )
    expected = {
        (w, s, f, n, r, v)
        for w, s, f, r, v in product(
            [18] if screen else [12, 16, 20],
            [311, 312, 313]
            if screen
            else ([971, 972, 973] if "confirm" in path else [951, 952]),
            families,
            range(3),
            ["old", "new"],
        )
        for n in ([1, 256, 65536] if screen else [256, min(1 << w, 65536)])
    }
    assert len(rows) == len(expected)
    for x in rows:
        w, s, f, n, r, v = (
            int(x["width"]),
            int(x["seed"]),
            x["family"],
            int(x["batch"]),
            int(x["rep"]),
            x["version"],
        )
        expected.remove((w, s, f, n, r, v))
        err = float(x["max_error"])
        assert 0 <= err < 1e-6
        if x["route"] == "ConstrainedPaths":
            errors.append(err)
            assert err < 1e-12
        cells[w, f, n, v].append(x)
        groups[w, s, f, n][v].append(x)

    def med(x, k="ms"):
        return median(float(a[k]) for a in x)

    gains = [
        (med(g["old"]) / med(g["new"]), k)
        for k, g in groups.items()
        if g["new"][0]["route"] == "ConstrainedPaths"
    ]
    print(
        len(rows),
        "rows",
        len(errors),
        "new route, max error",
        max(errors),
        "min paired gain",
        min(gains),
    )
    for w, f, n, v in sorted(cells):
        if v == "old":
            continue
        a, b = cells[w, f, n, "old"], cells[w, f, n, "new"]
        changed = sum(x["route"] == "ConstrainedPaths" for x in b)
        print(
            w,
            f,
            n,
            changed,
            f"{med(a):.3f}/{med(b):.3f}",
            f"{med(a, 'peak_MiB'):.2f}/{med(b, 'peak_MiB'):.2f}",
        )


if __name__ == "__main__":
    summarize(sys.argv[1])
