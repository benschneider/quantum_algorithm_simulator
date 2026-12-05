"""Time 22-wire joins and splits in instrumented workers, or isolate the index change."""

import argparse
import csv
import os
from pathlib import Path
import random
import subprocess
import sys


def elapsed(log):
    join = apply = split = transfer = copies = gates = 0
    for line in log.splitlines():
        tag, _, a, c, d = line.split(",")
        if tag == "copy":
            transfer += int(d)
            copies += 1
        elif tag == "gate":
            join += int(a)
            apply += int(c)
            split += int(d)
            gates += 1
        else:
            raise ValueError(line)
    if not (gates and copies and split >= transfer):
        raise ValueError("incomplete profile")
    ms = [x / 1e6 for x in (join, apply, split - transfer, transfer)]
    return (*ms, copies, gates)


def compare(builds, isolate, recheck):
    isolate = isolate or recheck
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if isolate:
        cases = [(4, f) for f in ("split", "mixed", "real", "balanced", "pairs")]
        if recheck:
            cases = [
                (t, f)
                for t in (4, 8)
                for f in (
                    "split",
                    "three",
                    "return",
                    "offset",
                    "triple",
                    "pairs",
                    "mixed",
                )
            ]
        writer.writerow(
            ("round", "width", "family", "threads", "build", "ms", "rss", "group")
        )
    else:
        cases = [(t, f) for t in (1, 4, 8) for f in ("split", "three", "return")]
        writer.writerow(
            (
                "round",
                "threads",
                "family",
                "build",
                "total",
                "join",
                "apply",
                "split_check",
                "transfer",
                "copies",
                "large_gates",
                "rss",
            )
        )
    rng = random.Random(311)
    if len({path.parent.name for path in builds}) != len(builds):
        raise ValueError("worker folders must have distinct names")
    for i in range(12 if isolate else 6):
        rng.shuffle(cases)
        for threads, family in cases:
            rng.shuffle(builds)
            for path in builds:
                proc = subprocess.run(
                    [path, "22", family],
                    check=True,
                    capture_output=True,
                    text=True,
                    env={**os.environ, "RAYON_NUM_THREADS": str(threads)},
                )
                total, rss, group = proc.stdout.strip().split(",")
                build = path.parent.name
                if isolate:
                    writer.writerow((i, 22, family, threads, build, total, rss, group))
                else:
                    writer.writerow(
                        (i, threads, family, build, total, *elapsed(proc.stderr), rss)
                    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workers", type=Path, nargs="+")
    parser.add_argument("--isolate", action="store_true")
    parser.add_argument("--recheck", action="store_true")
    args = parser.parse_args()
    compare(args.workers, args.isolate, args.recheck)
