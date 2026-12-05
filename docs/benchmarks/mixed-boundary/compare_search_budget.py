"""Compare the primary sweep or every previous fallback in the 1400–1463 trace."""

import csv
from pathlib import Path
import sys

from compare_order_search import compare, standard_cases


def fallbacks(path):
    seeds = set(range(1400, 1464))
    originals = set()
    with path.open() as stream:
        for row in csv.DictReader(stream):
            seed = int(row["seed"])
            if row["retry"] == "false":
                assert seed not in originals
                originals.add(seed)
                if float(row["best_ratio"]) < 1:
                    seeds.remove(seed)
            elif float(row["score12_ratio"]) < 1:
                seeds.remove(seed)
    assert originals == set(range(1400, 1464))
    return sorted(seeds)


def cases(screen=None):
    if screen is None:
        yield from standard_cases(True)
        seeds = range(1300, 1316)
    else:
        seeds = fallbacks(screen)
    yield from (("shuffled", seed) for seed in seeds)


if __name__ == "__main__":
    before, after, *screen = map(Path, sys.argv[1:])
    compare(before, after, boundary=True, cases=cases(*screen))
