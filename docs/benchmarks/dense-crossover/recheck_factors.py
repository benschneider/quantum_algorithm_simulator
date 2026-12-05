"""Warm grouped evolution at 16 wires for two repeat_factors binaries."""
import csv
import os
from pathlib import Path
import subprocess
import sys


def compare(before, after):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("trial", "n", "workers", "build", "fixture", "seed", "iteration", "ms"))
    families = ("boundary", "exchange")
    builds = (("old", before), ("current", after))
    expected = [
        [family, str(seed), str(i)]
        for family in families for seed in (53, 197, 311) for i in range(1, 7)
    ]
    for trial in range(6):
        order = -1 if trial % 2 else 1
        for t in (1, 2)[::order]:
            for label, worker in builds[::order]:
                cmd = [Path(worker).resolve(), "16", "6", *families]
                env = dict(os.environ, RAYON_NUM_THREADS=str(t))
                raw = subprocess.check_output(cmd, env=env, text=True)
                rows = list(csv.reader(raw.splitlines()))
                assert [r[:3] for r in rows] == expected
                out.writerows((trial, 16, t, label, *r) for r in rows)


if __name__ == "__main__":
    compare(*sys.argv[1:])
