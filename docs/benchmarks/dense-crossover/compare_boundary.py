"""Compare release builds of budget_boundary.rs, before then after."""
import csv
import hashlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from compare_release import run


def compare(before, after, path):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("width", "leaves", "limit", "workers", "trial", "build", "status", "seconds", "peak_MiB"))
    for n in (12, 22):
        size = 16 << n
        minimum = size + (32 << (n // 2))
        hole = size + size // 4
        high = size + size // 2
        limits = (high, minimum, hole) if n == 22 else (high, minimum - 1, minimum, hole - 1, hole, high - 1)
        for leaves in (2, 3):
            ref = None
            for trial in range(-1, 4 if n == 22 else 0):
                builds = [("before", before), ("after", after)]
                if trial in (1, 3):
                    builds.reverse()
                for limit in limits:
                    for workers in (1, 4):
                        for name, binary in builds:
                            args = [binary, str(n), str(leaves), str(limit)]
                            if trial == -1:
                                path.unlink(missing_ok=True)
                                args.append(path)
                            ((status, seconds),), peak = run(args, workers)
                            ok = limit >= minimum and (name == "after" or not size + (size >> leaves) <= limit < high)
                            assert (status == "ok") == ok, (n, leaves, limit, name, status)
                            if ok and trial == -1:
                                assert path.stat().st_size > size
                                with path.open("rb") as f:
                                    digest = hashlib.file_digest(f, "sha256").digest()
                                if ref is None:
                                    ref = digest
                                assert ref == digest
                            writer.writerow((n, leaves, limit, workers, trial, name, status, seconds, peak))


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        compare(*sys.argv[1:], Path(folder) / "state")
