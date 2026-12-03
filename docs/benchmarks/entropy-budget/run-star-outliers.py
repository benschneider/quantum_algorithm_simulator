"""Measure the terminal-H admission boundary, one guarded process at a time."""
import csv
import os
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXE = str(HERE.parents[2] / "target/release/entropy-budget")
CAP = 5_000_000_000
with (HERE.parent / "cz-tableau-graphs.csv").open() as file:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(file)]

cases = [
    ("four-hub", "0,1,2,3", []),
    ("five-hub", "0,1,2,3,4", []),
    ("four-leaves", "1,2,3,4", []),
    ("five-leaves", "1,2,3,4,5", []),
    ("late-spectator", "0,1,2,3,99", []),
    ("early-spectator", "0,1,2,3,99", ["early-spectator"]),
]

with (HERE / "star-outliers-production.csv").open("w") as csvfile:
    out = csv.writer(csvfile, lineterminator="\n")
    out.writerow(["edges", "mask", "case", "targets", "status", "peak_rss_bytes", "route", "gates",
                  "retained_bytes", "peak_evolution_heap_bytes", "scaled_error", "evolution_ns",
                  "stored_complex_slots", "largest_group"])
    for edges in [26, 27, 18]:
        for trial in range(3 if edges == 18 else 1):
            for name, targets, schedule in cases:
                args = [EXE, "star-control", str(edges), str(100 + edges), masks[trial], str(CAP), targets, *schedule]
                with tempfile.TemporaryFile(mode="w+") as log:
                    pid = os.posix_spawn(EXE, args, dict(os.environ, RAYON_NUM_THREADS="1"),
                                         file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
                    _, status, usage = os.wait4(pid, 0)
                    code = os.waitstatus_to_exitcode(status)
                    result = {0: "fits", 86: "heap_guard", 87: "rss_guard"}[code]
                    compact = name not in ("five-hub", "five-leaves")
                    assert (code == 0) == (compact or edges < 27), (edges, name, code)
                    log.seek(0)
                    fields = log.read().strip().split(",") if code == 0 else [""] * 8
                    assert len(fields) == 8 and usage.ru_maxrss <= CAP
                    if code == 0:
                        expected_slots = 2 * (100 - edges - 1) + (0 if compact else 1 << (edges + 1))
                        assert int(fields[6]) == expected_slots and int(fields[7]) == edges + 1
                        assert float(fields[4]) < 1e-5
                    out.writerow([edges, trial, name, targets, result, usage.ru_maxrss, *fields])
                    csvfile.flush()
