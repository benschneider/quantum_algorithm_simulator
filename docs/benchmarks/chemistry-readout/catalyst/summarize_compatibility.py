import csv
import sys
from collections import defaultdict
from itertools import product
from statistics import median


def report(filename):
    seeds = (1001, 1002) if "screen" in filename else (1021, 1022, 1023)
    if filename.endswith("group_confirm.csv"):
        seeds = (1081, 1082, 1083)
    if filename.endswith("index_final.csv"):
        seeds = (1121, 1122, 1123)
    families = ("late", "small-spread-8", "small-tail-12", "full-spread-4")
    expected = set(
        product(
            (12, 16, 20),
            seeds,
            families,
            ("uniform", "supported", "repeated"),
            range(3),
            ("old", "new"),
        )
    )
    groups = defaultdict(lambda: defaultdict(list))
    byseed = defaultdict(lambda: defaultdict(list))
    errors = []
    with open(filename) as source:
        for r in csv.DictReader(source):
            w, s, f, mode, rep, version = (
                int(r["width"]),
                int(r["seed"]),
                r["family"],
                r["distribution"],
                int(r["rep"]),
                r["version"],
            )
            expected.remove((w, s, f, mode, rep, version))
            groups[w, f, mode][version].append(r)
            byseed[w, s, f, mode][version].append(r)
            assert 0 <= float(r["max_error"]) < 1e-6
            assert float(r["ms"]) > 0 and float(r["peak_MiB"]) > 0
            if version == "new" and r["route"] == "ConstrainedPaths":
                errors.append(float(r["max_error"]))
                assert errors[-1] < 1e-12
            # Image rank + number of free bits = independent input bits
            # plus number of introduced variables for these fixtures.
            active = w if f.startswith("full") else w // 3
            introduced = 8 if f == "late" else int(f.split("-")[-1])
            assert int(r["image_rank"]) + int(r["free"]) == active + introduced
            if "costed" in r and version == "new":
                free = int(r["free"])
                count = int(
                    r["compatible"]
                    if filename.endswith("compatibility_screen.csv")
                    else r["costed"]
                )
                admit = free <= 6 and (count << free) <= min(2 << w, 1 << 20)
                assert admit == (r["route"] == "ConstrainedPaths"), r
    assert not expected

    def med(rows, k="ms"):
        return median(float(r[k]) for r in rows)

    ratios = [(med(c["old"]) / med(c["new"]), k) for k, c in byseed.items()]
    print(filename, len(byseed), "cells, worst", min(ratios), "error", max(errors))
    for k, c in sorted(groups.items()):
        a, b = c["old"], c["new"]
        print(
            *k,
            sum(r["route"] == "ConstrainedPaths" for r in b),
            f"{med(a):.3f}/{med(b):.3f}",
            f"{med(a, 'peak_MiB'):.2f}/{med(b, 'peak_MiB'):.2f}",
            f"{med(a) / med(b):.2f}x",
        )


if __name__ == "__main__":
    for filename in sys.argv[1:]:
        report(filename)
