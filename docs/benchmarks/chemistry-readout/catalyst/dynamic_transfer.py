"""Test an 18-wire work model on different widths and a fresh circuit seed."""

import csv
import random
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

from dynamic import FIELDS, circuit, input_file

# Frozen from predict_dynamic.py on dynamic.csv before measuring other widths.
NS = 1.2401283675517794
OFFSET_MS = 0.31294262662854777


def run(worker):
    jobs = list(product((16, 18, 20, 22), ("middle", "late"), range(3)))
    random.Random(911).shuffle(jobs)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["width", "seed", "when", "rep", "predicted_ms", *FIELDS])
    with tempfile.TemporaryDirectory() as d:
        file = Path(d) / "gates"
        for w, when, rep in jobs:
            body = 32 if w < 18 else 192
            pos = body if when == "late" else body // 2
            work = (2 ** (w + 1) - 2) + pos * 2 ** (w - 6) + (body + 12 - pos) * 2**w
            prediction = OFFSET_MS + work * NS / 1e6
            input_file(file, w, *circuit(w, w - 6, w, pos, 911))
            row = (
                subprocess.check_output([worker, file, "reserved", "timing"], text=True)
                .strip()
                .split(",")
            )
            assert int(dict(zip(FIELDS, row, strict=True))["entries"]) == work
            out.writerow([w, 911, when, rep, prediction, *row])


def check(worker):
    from dynamic import verify

    print("width,seed,when,max_error")
    with tempfile.TemporaryDirectory() as d:
        file = Path(d) / "gates"
        for w, when in product((16, 18, 20, 22), ("middle", "late")):
            body = 32 if w < 18 else 192
            pos = body if when == "late" else body // 2
            origin, split, gates = circuit(w, w - 6, w, pos, 911)
            input_file(file, w, origin, split, gates)
            err = verify(worker, file, w, origin, gates, ("reserved",))
            print(w, 911, when, err, sep=",")


if __name__ == "__main__":
    (check if sys.argv[-1] == "check" else run)(sys.argv[1])
