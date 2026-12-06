"""Transfer the frozen native estimates to V8 under three payload limits."""

from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path
import csv
import gzip
import json
import random
import subprocess
import sys
from taguchi_cross import circuit
from taguchi_map import ROOT, weights, COLS, FEATURES, times
from taguchi_map_report import write
from taguchi_map_transfer import SCALE


def fixture(row):
    n, g, rows, p, rate = circuit(row)
    spec = "uniform_cost," + ",".join(map(str, [*weights(), SCALE]))
    return "\n".join(
        [
            spec,
            str(n),
            str(rate),
            " ".join(map(str, p)),
            str(len(g)),
            *g,
            *[" ".join(map(str, x)) for x in rows],
        ]
    )


@contextmanager
def worker(wasm):
    js = Path(__file__).with_name("map_wasm.mjs")
    with subprocess.Popen(
        ["node", "--no-liftoff", js, wasm],
        text=True,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
    ) as p:

        def call(f, shots, budget):
            p.stdin.write(json.dumps([f, shots, budget]) + "\n")
            p.stdin.flush()
            data = defaultdict(list)
            for line in json.loads(p.stdout.readline()).splitlines()[1:]:
                row = dict(zip(COLS + FEATURES, map(int, line.split()), strict=True))
                data[row["method"]].append(row)
            assert set(data) in ({0, 1, 2, 3, 5, 6}, set(range(7)))
            assert all(len(v) == 7 for v in data.values())
            return data

        try:
            yield call
        finally:
            p.stdin.close()
    assert p.returncode == 0


def matrix(wasm):
    with open(ROOT / "map_transfer_matrix.csv") as f:
        prior = list(csv.DictReader(f))
    cases = []
    fixtures = {}
    with worker(wasm) as call:
        for r in prior[::4]:
            start = int(r["id"])
            f = fixture(r)
            fixtures[start] = f
            for kib in [16, 128, 1024]:
                data = call(f, 1, kib * 1024)
                eligible = int(4 in data)
                cross = float(r["cross"])
                if eligible:
                    a, b = times(data)
                    assert (b[:4] > b[4]).all()
                    cross = max((a[4] - a[:4]) / (b[:4] - b[4]))
                for j, m in enumerate([0.6, 1.1, 1.4, 2.0]):
                    cases.append(
                        dict(
                            r,
                            id=len(cases),
                            native_id=start + j,
                            kib=kib,
                            eligible=eligible,
                            cross=cross,
                            mult=m,
                            shots=round(m * cross),
                        )
                    )
    return cases, fixtures


def run(wasm):
    cases, fixtures = matrix(wasm)
    write("wasm_matrix.csv", cases)
    with gzip.open(ROOT / "wasm_raw.csv.gz", "wt") as f:
        out = csv.DictWriter(
            f, fieldnames=["id", "block", "rep", *COLS, *FEATURES], lineterminator="\n"
        )
        out.writeheader()
        for block in range(3):
            jobs = list(cases)
            random.Random(37661 + block).shuffle(jobs)
            with worker(wasm) as call:
                call(fixtures[0], 512, 1 << 20)
                for r in jobs:
                    data = call(
                        fixtures[r["native_id"] // 4 * 4], r["shots"], 1024 * r["kib"]
                    )
                    for rows in data.values():
                        for rep, d in enumerate(rows):
                            out.writerow(dict(id=r["id"], block=block, rep=rep, **d))
            print("block", block, flush=True)


if __name__ == "__main__":
    run(sys.argv[1])
