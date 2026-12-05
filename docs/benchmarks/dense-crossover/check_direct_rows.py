"""Separate build effects from direct row writes using direct-rows-probe.patch."""

import csv
import os
import random
import subprocess
import sys


def run(worker, mode, family):
    proc = subprocess.run(
        [worker, "22", family],
        env={**os.environ, "RAYON_NUM_THREADS": "4", "ROW_MODE": mode},
        capture_output=True,
        text=True,
        check=True,
    )
    ms, rss, group = proc.stdout.strip().split(",")
    hits = [int(line) for line in proc.stderr.splitlines()]
    return (ms, rss, group), hits


def compare(before, after, probe):
    rng = random.Random(311)
    families = ["split", "mixed", "real", "balanced", "pairs"]
    counts = {f: len(run(probe, "trace", f)[1]) for f in families}
    workers = [
        ("before", before, "clear"),
        ("after", after, "direct"),
        ("probe-clear", probe, "clear"),
        ("probe-direct", probe, "direct"),
    ]
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        (
            "round",
            "width",
            "family",
            "threads",
            "build",
            "ms",
            "rss",
            "group",
            "eligible_joins",
        )
    )
    for i in range(12):
        rng.shuffle(families)
        for family in families:
            rng.shuffle(workers)
            for tag, worker, mode in workers:
                sample, _ = run(worker, mode, family)
                w.writerow((i, 22, family, 4, tag, *sample, counts[family]))


if __name__ == "__main__":
    compare(*sys.argv[1:])
