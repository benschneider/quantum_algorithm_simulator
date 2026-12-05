"""Cold and warm repeats of the 22-wire mixed control in a four-worker pool."""

import csv
import os
import subprocess
import sys

if __name__ == "__main__":
    builds = list(zip(("before", "after"), sys.argv[1:3], strict=True))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["round", "build", "warm", "ms", "peak_MiB", "largest"])
    for i in range(12):
        for name, path in builds[:: -1 if i % 2 else 1]:
            for warm in ("0", "1"):
                stats = subprocess.check_output(
                    [path, "22", "mixed", "311", warm],
                    env={**os.environ, "RAYON_NUM_THREADS": "4"},
                    text=True,
                )
                writer.writerow([i, name, warm, *stats.strip().split(",")])
