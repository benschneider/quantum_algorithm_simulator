#!/usr/bin/env python3
"""Write side-by-side evolution and readout medians for a benchmark replay."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
CASE = ("workload", "qubits", "backend", "variant", "bond_cap")
EVOLUTION = ("elapsed_ns", "peak_live_heap_above_baseline_bytes", "peak_rss_bytes")
READOUT = ("evolution_ns", "index_build_ns", "lookup_batch_ns", "end_to_end_ns",
           "peak_live_heap_above_baseline_bytes", "peak_rss_bytes")


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def cases(rows, keys, stage=None):
    grouped = defaultdict(list)
    for row in rows:
        if stage is None or row["stage"] == stage:
            grouped[tuple(row[key] for key in keys)].append(row)
    return grouped


def summarize(rows, metrics):
    successful = [row for row in rows if row["status"] == "ok"]
    status = ", ".join(sorted({row["status"] for row in rows})) or "missing"
    values = [median(int(row[metric]) for row in successful) for metric in metrics] if successful else [""] * len(metrics)
    return [status, len(successful), *values]


def compare(path, keys, metrics, before, current):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        fields = ("status", "repetitions", *metrics)
        writer.writerow([*keys, *(f"{side}_{field}" for side in ("before", "current") for field in fields)])
        for key in dict.fromkeys([*before, *current]):
            writer.writerow([*key, *summarize(before.get(key, []), metrics),
                             *summarize(current.get(key, []), metrics)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path)
    parser.add_argument("--archive", type=Path, default=HERE / "benchmark.csv")
    args = parser.parse_args()
    replay = args.replay
    archive = cases(read(args.archive), CASE, "measure")
    current = cases(read(replay / "benchmark.csv"), CASE, "measure")
    compare(replay / "evolution-comparison.csv", CASE, EVOLUTION, archive, current)

    rows = read(replay / "tableau-readout.csv")
    keys = ("workload", "qubits", "variant", "lookup_count", "probe_list_length")
    before = cases((row for row in rows if row["implementation"] == "before"), keys)
    current = cases((row for row in rows if row["implementation"] == "current"), keys)
    compare(replay / "readout-comparison.csv", keys, READOUT, before, current)


if __name__ == "__main__":
    main()
