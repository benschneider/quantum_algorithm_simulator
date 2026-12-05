"""Exercise different query batches on shuffled circuits 1209 and 1210."""

import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from run import HERE, measured
from block_trials import addresses
from random_block_scaling import random_gates


def check(before, after, *, wide=False, fixed=None, seeds=(1209, 1210)):
    batches = {
        f"scattered-{n}": addresses(22, n, "scattered")
        for n in (1, 32, 128, 256, 512, 1024)
    }
    if wide:
        batches["scattered-4096"] = addresses(22, 4096, "scattered")
    batches["clustered-256"] = addresses(22, 256, "clustered")
    batches["duplicates-256"] = addresses(22, 16, "scattered") * 16
    builds = [("before", before), ("after", after)]
    if fixed:
        builds.insert(0, ("fixed", fixed))
        batches = {
            f"scattered-{n}": addresses(22, n, "scattered") for n in (1024, 4096)
        }
    unique = sorted(set(q for batch in batches.values() for q in batch))
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "seed batch trial build method ms peak_MiB qulacs_error digest".split()
    )
    with tempfile.TemporaryDirectory() as tmp:
        gates, queries, values = [Path(tmp) / s for s in ("gates", "queries", "out")]
        for seed in seeds:
            gates.write_text("\n".join(random_gates("shuffled", seed)))
            queries.write_text("\n".join(map(str, unique)))
            subprocess.run(
                [
                    sys.executable,
                    HERE / "run.py",
                    "worker",
                    "22",
                    gates,
                    queries,
                    values,
                ],
                stdout=sys.stderr,
                check=True,
            )
            result = np.fromfile(values, "<c16")
            assert result.shape == (len(unique),)
            lookup = dict(zip(unique, result))
            for name, batch in batches.items():
                ref = np.array([lookup[q] for q in batch])
                queries.write_text("\n".join(map(str, batch)))
                prev = {}
                for trial in range(6 if fixed else 4):
                    for side, worker in builds[:: (-1) ** trial]:
                        (method, ms), _, peak = measured(
                            [worker, 22, gates, queries, values], 4
                        )
                        raw = values.read_bytes()
                        assert len(raw) == 16 * len(batch)
                        assert prev.setdefault(method, raw) == raw
                        err = np.max(abs(np.frombuffer(raw, "<c16") - ref))
                        assert err < (1e-12 if method == "Blocks" else 1e-7)
                        out.writerow(
                            (
                                seed,
                                name,
                                trial,
                                side,
                                method,
                                ms,
                                peak,
                                err,
                                hashlib.sha256(raw).hexdigest(),
                            )
                        )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--seeds", type=int, nargs="+", default=[1209, 1210])
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--wide", action="store_true", help="include 4096 queries")
    group.add_argument(
        "--fixed",
        type=Path,
        help="three-way comparison on 1024 and 4096 queries with a fixed-retry build",
    )
    check(**vars(parser.parse_args()))
