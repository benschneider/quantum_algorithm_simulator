"""Compare staged repeat_factors builds on phase-heavy and mixed circuits."""
import argparse
import csv
from pathlib import Path
import sys

from compare_release import run
from compare_factors import SEEDS


def compare(builds):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("round", "wires", "workers", "build", "peak_MiB", "fixture", "seed", "iteration", "ms"))
    for trial in range(2):
        order = 1 if trial == 0 else -1
        for width in (12, 16, 18, 20):
            for count in (1, 4, 8)[::order]:
                for name, path in builds[::order]:
                    # Separate processes give a peak for each family and width.
                    for family in ("phase", "boundary"):
                        samples, peak = run([path, str(width), "2", family], count)
                        keys = [(row[0], int(row[1]), int(row[2])) for row in samples]
                        if keys != [(family, s, i) for s in SEEDS for i in (1, 2)]:
                            raise ValueError(f"unexpected fixtures from {path}")
                        out.writerows((trial, width, count, name, peak, *row) for row in samples)


if __name__ == "__main__":
    names = ["baseline", "probe", "runs", "parallel"]
    parser = argparse.ArgumentParser(description=__doc__)
    for name in names:
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    compare([(name, getattr(args, name).resolve()) for name in names])
