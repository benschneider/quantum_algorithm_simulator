"""Benchmark parity-coordinate factors against authored-wire factors and automatic execution."""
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
families = ("visible", "hidden", "scrambled", "coupled", "scrambled-coupled")
cases = [(n, layout, family) for n in (12, 18, 60) for family in families for layout in (0, 4517)]


def run(case, mode):
    cmd = [args.worker.resolve(), "basis", *map(str, case), mode]
    return subprocess.check_output(cmd, text=True, timeout=120,
                                   env={**os.environ, "RAYON_NUM_THREADS": "1"}).strip().split(",")


eligible = {}
with (args.output_dir / "parity-basis-verification.csv").open("x", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    header = ("family width layout status blocks coefficient_slots old_wire_entries probes "
              "dense_max_abs auto_max_abs automatic block_oracle_shots enumerated_match "
              "prefix_match block_stream_native_matches native_checked prefix_edges").split()
    out.writerow(header)
    for case in cases:
        row = run(case, "verify")
        assert len(row) == len(header), row
        out.writerow(row)
        d = dict(zip(header, row))
        modes = ["auto"] if case[0] <= 18 else []
        if d["status"] == "ok":
            if d["old_wire_entries"]:
                modes.append("wire")
            modes.append("latent")
            if int(d["enumerated_match"]):
                modes.append("grouped")
            if int(d["prefix_match"]):
                modes.append("prefix")
        eligible[case] = modes

with (args.output_dir / "parity-basis-trials.csv").open("x", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow("trial family width layout method backend gates entries build_ms lookup_ms sample_ms total_ms peak_rss_bytes".split())
    for trial in range(args.repeats):
        for i, case in enumerate(cases):
            modes = eligible[case]
            if modes:
                split = (i+trial) % len(modes)
                for mode in modes[split:] + modes[:split]:
                    out.writerow([trial+1, *run(case, mode)])
                    f.flush()
