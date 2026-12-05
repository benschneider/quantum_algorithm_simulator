"""Compare two release builds of small_factors.rs and emit paired native samples."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

WIDTHS = {
    "boundary": (12, 15, 16, 17, 18, 20),
    "matrix": (10, 12, 15, 16),
    "coupled": (4, 10, 16, 18),
    "exchange": (10, 12, 16, 18, 20),
}
DEFAULT_FAMILIES = tuple(WIDTHS)
WIDTHS["phase"] = (8, 9, 12, 16, 18, 20)
SEEDS = (53, 197, 311)


def compare(family, workers, folder, writer, counts=(1, 2, 4)):
    expected_rows = [(n, seed, 2 * n + 149) for n in WIDTHS[family] for seed in SEEDS]
    reference = None
    for trial in range(-1, 4):
        order = -1 if trial % 2 else 1
        for threads in counts[::order]:
            for build, worker in workers[::order]:
                path = folder / f"{family}-{build}-{threads}"
                cmd = [worker, path, family]
                if trial >= 0:
                    cmd.append("time-only")
                result = subprocess.check_output(
                    cmd, text=True, env=dict(os.environ, RAYON_NUM_THREADS=str(threads))
                )
                rows = list(csv.reader(result.splitlines()))
                if [tuple(map(int, row[:3])) for row in rows] != expected_rows:
                    raise ValueError(f"unexpected {family} fixtures from {worker}")
                if trial == -1:
                    if path.stat().st_size <= 16 * sum(
                        1 << n for n, _, _ in expected_rows
                    ):
                        raise ValueError(f"incomplete export from {worker}")
                    with path.open("rb") as f:
                        digest = hashlib.file_digest(f, "sha256").hexdigest()
                    path.unlink()
                    if reference is None:
                        reference = digest
                    if digest != reference:
                        raise ValueError(
                            f"{family} output differs for {build} at {threads} threads"
                        )
                else:
                    writer.writerows(
                        (family, trial, threads, build, *row) for row in rows
                    )
    print(f"{family} verified SHA-256 {reference}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--families", nargs="+", choices=WIDTHS, default=DEFAULT_FAMILIES)
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 2, 4])
    args = parser.parse_args()
    if min(args.threads) < 1:
        parser.error("thread counts must be positive")
    builds = [("base", args.baseline.resolve()), ("final", args.candidate.resolve())]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["fixture", "trial", "threads", "build", "n", "seed", "depth", "seconds"]
    )
    with tempfile.TemporaryDirectory() as folder:
        for family in args.families:
            compare(family, builds, Path(folder), writer, args.threads)


if __name__ == "__main__":
    main()
