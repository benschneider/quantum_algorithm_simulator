"""Matched cold and repeated reads from one prepared circuit per process."""
import argparse
import csv
import os
from pathlib import Path
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("worker", type=Path)
parser.add_argument("output_dir", type=Path)
parser.add_argument("--repeats", type=int, default=5)
args = parser.parse_args()
args.output_dir.mkdir(exist_ok=True, parents=True)
cases = [(n, rank, layout, family)
         for n, rank, family in [(12, 6, "hybrid"), (20, 6, "hybrid"), (20, 12, "hybrid"),
                                 (16, 15, "local"), (21, 21, "triples"), (60, 60, "triples"),
                                 (48, 6, "quadratic")]
         for layout in (0, 4517)]


def run(case, mode):
    command = [args.worker.resolve(), "cdf", *map(str, case), mode]
    return subprocess.check_output(command, env={**os.environ, "RAYON_NUM_THREADS": "1"},
                                   text=True, timeout=120).strip().split(",")


with (args.output_dir / "parity-cdf-verification.csv").open("x", newline="") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow("family width rank layout automatic index_entries cdf_entries probes auto_max_abs auto_max_relative_nonzero dense_max_abs ordered_shots".split())
    for case in cases:
        writer.writerow(run(case, "verify"))

with (args.output_dir / "parity-cdf-trials.csv").open("x", newline="") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow("trial family width rank layout method gates index_entries retained_cdf_entries first_batch_ms cold_ms next_15_batches_ms total_ms rss_bytes".split())
    for trial in range(args.repeats):
        for i, case in enumerate(cases):
            modes = ["auto", "rebuild", "reuse"]
            if case[1] <= 16:
                modes.append("flat")
            offset = (trial+i) % len(modes)
            for mode in modes[offset:] + modes[:offset]:
                writer.writerow([trial+1, *run(case, mode)])
                out.flush()
