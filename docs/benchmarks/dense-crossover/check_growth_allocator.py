"""Check full outputs under forced moving and refused large reallocations."""

from pathlib import Path
import csv
import hashlib
import io
import os
import subprocess
import sys
import tempfile


def check(before, after, trace):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "family",
            "allocator",
            "ms",
            "peak_rss_MiB",
            "max_live_large_MiB",
            "same_address",
            "refused",
            "sha256",
        ]
    )
    with tempfile.TemporaryDirectory() as tmp, trace.open("w") as stream:
        events = csv.writer(stream, lineterminator="\n")
        events.writerow(
            ["family", "allocator", "old", "new", "same_pointer", "live_large"]
        )
        output = Path(tmp) / "out"
        for family in ("real", "mixed", "pairs"):
            reference = None
            for mode in ("base", "normal", "move", "fail"):
                proc = subprocess.run(
                    [before if mode == "base" else after, "22", family, output],
                    env={
                        **os.environ,
                        "RAYON_NUM_THREADS": "4",
                        "GROWTH": "normal" if mode == "base" else mode,
                    },
                    text=True,
                    check=True,
                    capture_output=True,
                )
                stat, refused = proc.stdout.splitlines()
                assert (int(refused) > 0) == (mode == "fail")
                ms, rss, _ = stat.split(",")
                assert output.stat().st_size > 16 * (1 << 22)
                with output.open("rb") as file:
                    digest = hashlib.file_digest(file, "sha256").hexdigest()
                reference = reference or digest
                assert digest == reference
                rows = list(csv.DictReader(io.StringIO(proc.stderr)))
                for row in rows:
                    events.writerow([family, mode, *row.values()])
                writer.writerow(
                    [
                        family,
                        mode,
                        ms,
                        rss,
                        max(int(r["live_large"]) for r in rows) / 2**20,
                        sum(int(r["same_pointer"]) for r in rows),
                        refused,
                        digest,
                    ]
                )


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
