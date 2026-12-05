"""Time automatic phase queries and check every complex output bit."""
import csv
import hashlib
from pathlib import Path
from statistics import median
import sys

from compare_release import run


def compare(before, after):
    builds = [("before", Path(before).resolve()), ("after", Path(after).resolve())]
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("width", "case", "trial", "workers", "build", "first_s", "warm_s",
                  "plan", "resolved", "grouped_slots", "batch", "digest"))
    for width in (15, 16, 18, 20):
        for tail in ("128", "tilted"):
            reference = None
            for trial in range(4):
                order = 1 if trial % 2 == 0 else -1
                for count in (2, 4, 8)[::order]:
                    for label, path in builds[::order]:
                        samples, _ = run([path, str(width), tail], count)
                        assert len(samples) == 5
                        for row in samples:
                            bits = bytes.fromhex(row[-1])
                            assert len(bits) == 64 * 16
                            if reference is None:
                                reference = row[1:]
                            assert reference == row[1:], (width, tail, trial, count, label)
                        out.writerow((width, tail, trial, count, label, samples[0][0],
                                      median(float(r[0]) for r in samples[1:]),
                                      *row[1:-1], hashlib.sha256(bits).hexdigest()))


if __name__ == "__main__":
    compare(*sys.argv[1:])
