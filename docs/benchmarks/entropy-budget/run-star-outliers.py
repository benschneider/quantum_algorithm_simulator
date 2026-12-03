"""Measure the star placement controls and compare five-H shots with exact weights on macOS."""
import argparse
import csv
import os
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAP = 5_000_000_000
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--worker", type=Path, default=HERE.parents[2] / "target/release/entropy-budget")
parser.add_argument("--before-hub-split", action="store_true", help="expect the dense five-H fallback")
parser.add_argument("--output", type=Path)
args = parser.parse_args()
exe = str(args.worker.resolve())
with (HERE.parent / "cz-tableau-graphs.csv").open() as file:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(file)]


def run(arguments):
    with tempfile.TemporaryFile(mode="w+") as log:
        pid = os.posix_spawn(exe, [exe, *arguments], dict(os.environ, RAYON_NUM_THREADS="1"),
                             file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
        _, status, usage = os.wait4(pid, 0)
        log.seek(0)
        return os.waitstatus_to_exitcode(status), usage.ru_maxrss, log.read().strip().split(",")


cases = [
    ("four-hub", "0,1,2,3", []),
    ("five-hub", "0,1,2,3,4", []),
    ("four-leaves", "1,2,3,4", []),
    ("five-leaves", "1,2,3,4,5", []),
    ("late-spectator", "0,1,2,3,99", []),
    ("early-spectator", "0,1,2,3,99", ["early-spectator"]),
]
default_output = "hub-split-before.csv" if args.before_hub_split else "hub-split.csv"
with (args.output or HERE / default_output).open("w") as csvfile:
    out = csv.writer(csvfile, lineterminator="\n")
    out.writerow(["edges", "mask", "case", "targets", "status", "peak_rss_bytes", "route", "gates",
                  "retained_bytes", "peak_evolution_heap_bytes", "scaled_error", "evolution_ns",
                  "stored_complex_slots", "largest_group", "shot_check_peak_rss_bytes",
                  "shots_matching_exact_of_768", "sampling_ns"])
    for edges in (18, 26, 27):
        for trial, mask in enumerate(masks[:3]):
            for name, targets, schedule in cases:
                five = name in ("five-hub", "five-leaves")
                if edges != 18 and trial and not five:
                    continue
                base = ["star-control", str(edges), str(100 + edges), mask, str(CAP), targets]
                code, rss, fields = run([*base, *schedule])
                compact = not (args.before_hub_split and five)
                assert (code == 0) == (compact or edges < 27), (edges, name, code)
                result = {0: "fits", 86: "heap_guard", 87: "rss_guard"}[code]
                assert rss <= CAP
                shot_fields = [""] * 3
                if code == 0:
                    assert len(fields) == 8 and fields[0] == "grouped"
                    slots = int(fields[6])
                    expected_slots = 2 * (99 - edges) + (0 if compact else 1 << (edges + 1))
                    assert slots == expected_slots, (edges, name, slots)
                    assert int(fields[7]) == edges + 1 and float(fields[4]) < (1e-12 if compact else 1e-5)
                    if five:
                        shot_code, shot_rss, shot_result = run([*base, "check-five-shots"])
                        assert shot_code == 0 and shot_rss <= CAP and len(shot_result) == 2
                        matches, sampling_ns = map(int, shot_result)
                        if not args.before_hub_split:
                            assert matches == 768, (edges, trial, name, matches)
                        shot_fields = [shot_rss, matches, sampling_ns]
                else:
                    fields = [""] * 8
                out.writerow([edges, trial, name, targets, result, rss, *fields, *shot_fields])
                csvfile.flush()
