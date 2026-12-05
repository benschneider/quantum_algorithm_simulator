"""Check hit/miss behavior from a worker built with the memo trace patch."""

import csv
from pathlib import Path
import subprocess
import sys
import tempfile
from compare_repeated_blocks import CASES, inputs


def trace(worker, support=False):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("seed count frame pass decision orders retained_bytes".split())
    with tempfile.TemporaryDirectory() as path:
        tmp = Path(path)
        for seed, count in ((1420, 256),) if support else CASES:
            frames, _ = inputs(tmp, seed, count, support)
            lines = subprocess.run(
                [worker, tmp], capture_output=True, text=True, check=True
            ).stderr.splitlines()
            i = -1
            retained = {}
            for k, line in enumerate(lines):
                if line == "FRAME":
                    i += 1
                if line.startswith("MEMO,"):
                    _, tag, status, orders = line.split(",")
                    if (
                        status == "miss"
                        and k + 1 < len(lines)
                        and lines[k + 1].startswith("STORE,")
                    ):
                        retained[tag] = int(lines[k + 1].split(",")[1])
                    out.writerow(
                        [
                            seed,
                            count,
                            frames[i][0],
                            tag,
                            status,
                            orders,
                            retained.get(tag, 0),
                        ]
                    )
            assert i + 1 == len(frames)


if __name__ == "__main__":
    trace(Path(sys.argv[1]), support="--support" in sys.argv[2:])
