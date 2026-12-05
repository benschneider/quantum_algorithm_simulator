"""Compare planner and realized states around the speculative MPS rank limit."""

import csv
import hashlib
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compare(paths):
    builds = list(zip(["before", "after"], paths, strict=True))
    cases = [("hidden", n, t) for n in [4, 6, 7, 8] for t in [1, 4]] + [
        (f, n, 1) for f in ["phase", "masked", "tilt", "visible"] for n in [7, 8]
    ]
    rng = random.Random(197)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "round",
            "fixture",
            "pairs",
            "workers",
            "build",
            "ms",
            "peak_MiB",
            "cpu_ms",
            "planned",
            "actual",
            "digest",
        ]
    )
    refs = {}
    with tempfile.TemporaryDirectory() as d:
        file = Path(d) / "output"
        for i in range(4):
            rng.shuffle(cases)
            for f, n, t in cases:
                rng.shuffle(builds)
                for name, worker in builds:
                    args = [worker, f, str(n), "auto", "0" if i == 0 else "4"]
                    if not i:
                        args.append(file)
                    row = (
                        subprocess.check_output(
                            args,
                            text=True,
                            env={**os.environ, "RAYON_NUM_THREADS": str(t)},
                        )
                        .strip()
                        .split(",")
                    )
                    digest = ""
                    if not i:
                        data = file.read_bytes()
                        assert data and (row[-1] == "error" or len(data) > 768 * 16)
                        digest = hashlib.sha256(data).hexdigest()
                        key = (f, n)
                        v = (*row[-2:], digest)
                        assert refs.setdefault(key, v) == v, (name, key, t)
                    out.writerow([i, f, n, t, name, *row, digest])
                    sys.stdout.flush()


if __name__ == "__main__":
    if sys.argv[1] == "build":
        sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
        from run import build

        target = Path(sys.argv[2]).resolve()
        target.mkdir(parents=True, exist_ok=True)
        build(target, HERE / "rank_probe.rs", ("libc",))
    else:
        compare(sys.argv[1:])
