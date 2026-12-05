"""Compare short, disjoint, repeatedly split and mixed grouped prefixes."""
import argparse
import csv
import hashlib
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory

from compare_release import run


def compare(before, after, path, counts=(2, 4, 8), mixed_widths=(16, 20), phase=False, undo=False):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("width", "case", "workers", "trial", "build", "first_s", "warm_s", "peak_MiB"))
    controls = [(512, "pairs"), (16, "0"), (16, "1"), (16, "16")]
    if phase:
        controls.extend((16, f"phase-{length}") for length in (0, 1, 2, 8))
        controls.extend((n, f"phase-{tail}") for n in (15, 16, 18, 20) for tail in (128, "undo", "tilted"))
    if undo:
        mixed_widths = ()
        controls = [(n, f"phase-{kind}") for n in (16, 20, 22) for kind in
                    ("undo", "forward", "shuffle", "imaginary", "unequal", "tilted")]
    for n, case in controls + [(width, "mixed") for width in mixed_widths]:
        reference = None
        for trial in range(-1, 4):
            order = 1 if trial % 2 == 0 else -1
            for workers in counts[::order]:
                for label, binary in [("before", before), ("after", after)][::order]:
                    reps = 0 if trial == -1 else 3 if case != "pairs" and n >= 18 else 10
                    args = [binary, str(n), case, str(reps)]
                    if not reps:
                        path.unlink(missing_ok=True)
                        args.append(path)
                    rows, peak = run(args, workers)
                    assert [int(r[0]) for r in rows] == list(range(reps + 1))
                    if not reps:
                        assert path.stat().st_size > 16 * (256 if n == 512 else 1 << n)
                        with path.open("rb") as f:
                            digest = hashlib.file_digest(f, "sha256").digest()
                        if reference is None:
                            reference = digest
                        assert digest == reference
                    else:
                        out.writerow((n, case, workers, trial, label, rows[0][1], median(float(r[1]) for r in rows[1:]), peak))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before")
    parser.add_argument("after")
    parser.add_argument("--threads", type=int, nargs="+", default=[2, 4, 8])
    parser.add_argument("--mixed-widths", type=int, choices=range(4, 23), nargs="+", default=[16, 20])
    parser.add_argument("--phase", action="store_true", help="include phase growth and cancellation")
    parser.add_argument("--undo", action="store_true", help="compare dense phase detachment fixtures")
    args = parser.parse_args()
    if min(args.threads) < 1:
        parser.error("worker counts must be positive")
    with TemporaryDirectory() as folder:
        compare(args.before, args.after, Path(folder) / "state", args.threads, args.mixed_widths, args.phase, args.undo)
