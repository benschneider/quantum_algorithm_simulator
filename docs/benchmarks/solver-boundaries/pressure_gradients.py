"""Time public repeated bindings and compare every output bit across worker counts."""

import csv
import hashlib
import math
import os
from pathlib import Path
import struct
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "repeated-gradients"))
from deep_chain_bench import (
    bench,
    build_worker,
    fixture,
    points_file,
    route,
    write_fixture,
)


def main(work, worker):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "case gates terms bindings workers trial route ms_per_binding peak_MiB digest".split()
    )
    gates, angles = work / "gates", work / "angles"
    for ladder, depth in [(False, 6), (False, 8), (True, 4), (True, 6)]:
        f = fixture(128, depth, ladder)
        write_fixture(f, gates)
        points_file(angles, f.points)
        reference = None
        methods = {}
        for trial in range(3):
            for w in (1, 4) if trial % 2 == 0 else (4, 1):
                os.environ["RAYON_NUM_THREADS"] = str(w)
                if w not in methods:
                    methods[w] = route(worker, gates, angles, 1)
                elapsed, peak, rows = bench.measure([worker, "reused", gates, angles])
                data = bytearray()
                for row, point in zip(rows, f.points, strict=True):
                    assert len(row) == len(point) + 1 and all(map(math.isfinite, row))
                    data.extend(struct.pack(f"<{len(row)}d", *row))
                if reference is None:
                    reference = data
                assert data == reference, (f.name, w)
                writer.writerow(
                    [
                        f.name,
                        len(f.gates),
                        len(f.terms),
                        len(rows),
                        w,
                        trial,
                        methods[w],
                        elapsed / len(rows) / 1e6,
                        peak,
                        hashlib.sha256(data).hexdigest(),
                    ]
                )
                sys.stdout.flush()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        main(
            work, sys.argv[1] if len(sys.argv) > 1 else build_worker(work, "candidate")
        )
