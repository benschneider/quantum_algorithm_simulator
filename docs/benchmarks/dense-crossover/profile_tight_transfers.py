"""Measure bounded transfers with rejoin_capacity workers and optional stage timers."""

import argparse
import csv
import os
from pathlib import Path
import random
import subprocess
import sys

from profile_split_stages import elapsed


def call(worker, case, trace=False):
    width, kind, threads, policy = case
    env = {**os.environ, "RAYON_NUM_THREADS": str(threads)}
    if trace:
        env["TRANSFER_TRACE"] = "1"
    else:
        env.pop("TRANSFER_TRACE", None)
    proc = subprocess.run(
        [worker, str(width), kind, "8", policy],
        env=env,
        text=True,
        capture_output=True,
        check=True,
    )
    status, seconds = proc.stdout.strip().split(",")
    if status != "ok":
        raise ValueError((worker, case, status))
    return 1e3 * float(seconds), proc.stderr


def maps(worker, writer):
    writer.writerow(
        (
            "fixture",
            "number",
            "length",
            "mask",
            "side",
            "scale",
            "bitmap",
            "source_blocks",
            "clear_blocks",
            "skip_blocks",
        )
    )
    for kind in ("zero", "plus", "three"):
        _, log = call(worker, (22, kind, 4, "tight"), trace=True)
        records = [
            row.split(",")[1:] for row in log.splitlines() if row.startswith("map,")
        ]
        if not records:
            raise ValueError("expected TRANSFER_TRACE instrumentation")
        for number, (n, mask, side, scale, bitmap) in enumerate(records):
            n, mask, side, bitmap = map(int, (n, mask, side, bitmap))
            width = n // 64
            source = clear = skip = 0

            def block(i):
                return (2 * i - i % mask + side) // width

            for b in range(32):
                first, last = block(b * width), block((b + 1) * width - 1)
                if bitmap & ((1 << first) | (1 << last)):
                    source += 1
                elif bitmap & (1 << b):
                    clear += 1
                else:
                    skip += 1
            writer.writerow(
                (kind, number, n, mask, side, scale, hex(bitmap), source, clear, skip)
            )


def compare(workers, mode, rotated=False):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if mode == "maps":
        [worker] = workers
        maps(worker, writer)
        return
    if len({w.parent.name for w in workers}) != len(workers):
        raise ValueError("use distinct build directory names")
    stages = mode == "stages"
    labels = ["round", "width", "family", "threads", "policy", "build", "ms"]
    if stages:
        labels.extend(
            ("join", "apply", "split_check", "transfer", "copies", "large_gates")
        )
    writer.writerow(labels)
    kinds = ["zero", "plus", "three"]
    if rotated:
        kinds.append("rotated")
    cases = [
        (n, kind, threads, policy)
        for n in ([18, 22] if mode == "pilot" else [22])
        for kind in kinds
        for threads in ([4, 8] if mode == "pilot" else [1, 4, 8])
        for policy in (["tight", "fresh"] if mode != "pilot" else ["tight"])
    ]
    rng = random.Random(311)
    for i in range({"pilot": 7, "stages": 6, "recheck": 12}[mode]):
        rng.shuffle(cases)
        for case in cases:
            rng.shuffle(workers)
            for worker in workers:
                ms, log = call(worker, case)
                times = elapsed(log) if stages else ()
                writer.writerow((i, *case, worker.parent.name, ms, *times))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("pilot", "stages", "maps", "recheck"))
    parser.add_argument("workers", type=Path, nargs="+")
    parser.add_argument(
        "--rotated", action="store_true", help="include a fully populated CZ circuit"
    )
    args = parser.parse_args()
    compare(args.workers, args.mode, args.rotated)
