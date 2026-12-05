"""Time and verify all compact fallbacks from the earlier and fresh screens."""

import csv
from pathlib import Path
import sys

from compare_order_search import compare
from run import HERE


def cases(screen):
    with (HERE / "projection-counts-digests.csv").open() as f:
        for r in csv.DictReader(f):
            if r["workers"] == "4" and r["method"] == "Compact":
                yield r["family"], int(r["seed"])
    with screen.open() as f:
        rows = list(csv.DictReader(f))
    assert [int(r["seed"]) for r in rows] == list(range(1500, 1564))
    for r in rows:
        if r["old_method"] == "Compact":
            yield "shuffled", int(r["seed"])


if __name__ == "__main__":
    before, after, screen = map(Path, sys.argv[1:])
    compare(before, after, boundary=True, cases=cases(screen))
