"""Compare two engine builds using the same recorded branch-angle inputs."""

import csv
import random
import subprocess
import sys
import tempfile
from pathlib import Path

from compare_angle_batch import digest


def compare(before, after, folder):
    assert digest(before) != digest(after)
    cases = [(n, w, cap) for n, w in [(28, 10), (60, 12)] for cap in [1, 4, 8]]
    builds = [("before", before), ("after", after)]
    rng = random.Random(197)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["round", "orbitals", "cap", "build", "ms", "peak_MiB", "cpu_ms", "digest"]
    )
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "output"
        for i in range(4):
            rng.shuffle(cases)
            for n, w, cap in cases:
                rng.shuffle(builds)
                for name, worker in builds:
                    args = [
                        worker,
                        folder / f"{n}.angles",
                        str(w),
                        str(cap),
                        "reuse",
                        "full",
                        "2" if i else "1",
                    ]
                    if not i:
                        args.append(output)
                    row = subprocess.check_output(args, text=True).strip().split(",")
                    check = ""
                    if not i:
                        check = digest(output)
                        assert check == digest(folder / f"{n}.reference")
                    writer.writerow([i, n, cap, name, *row, check])
                    sys.stdout.flush()


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
