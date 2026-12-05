"""Profile three counters through the same instrumented public lookup."""

import csv
from pathlib import Path
import subprocess
import sys
import tempfile

from block_trials import addresses
from random_block_scaling import random_gates


def trace(before, simple, after):
    header = "seed batch trial build reduced orders search_ns counting_ns charged_probes masks bits1_4 bits5_8 bits9_12 bits13_16 bits17_plus"
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(header.split())
    workers = [("before", before), ("simple", simple), ("after", after)]
    with tempfile.TemporaryDirectory() as tmp:
        gates, q, values = [Path(tmp) / s for s in ("gates", "q", "out")]
        for seed in (1209, 1210):
            gates.write_text("\n".join(random_gates("shuffled", seed)))
            for batch in (256, 1024, 4096):
                q.write_text("\n".join(map(str, addresses(22, batch, "scattered"))))
                expected = None
                for trial in range(4):
                    for name, worker in workers[:: (-1) ** trial]:
                        result = subprocess.run(
                            [worker, "22", gates, q, values],
                            text=True,
                            capture_output=True,
                            check=True,
                        )
                        records = []
                        for line in result.stderr.splitlines():
                            if line.startswith("TRACE,"):
                                fields = line.split(",")[1:]
                                assert len(fields) == 11
                                records.append(fields[:2] + fields[4:])
                                out.writerow([seed, batch, trial, name, *fields])
                        assert records
                        full = (
                            records,
                            values.read_bytes(),
                            result.stdout.split(",")[0],
                        )
                        if expected is None:
                            expected = full
                        assert full == expected


if __name__ == "__main__":
    trace(*map(Path, sys.argv[1:]))
