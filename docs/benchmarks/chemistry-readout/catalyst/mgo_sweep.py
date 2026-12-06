"""Run each model under its own budget and retain every point."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from mgo_budget import HERE, THREADS
from water_cycle import build


def run(bridge):
    main = ("composite", "aug-cc-pvdz", 8)
    short = (1.72, 1.78, 1.84)
    jobs = [main] * 3 + [
        (*main, 1.74, 1.78, 1.82, 1.86),
        ("composite", "def2-svpd", 8),
        ("nevpt", "aug-cc-pvdz", 7),
        ("nevpt", "aug-cc-pvdz", 8),
        ("nevpt", "aug-cc-pvdz", 7, *short),
        ("nevpt", "aug-cc-pvtz", 7, *short),
    ]
    runs = []
    for mode, basis, n, *grid in jobs:
        data = subprocess.check_output(
            [
                sys.executable,
                HERE / "mgo_budget.py",
                basis,
                str(n),
                bridge,
                *map(str, grid),
            ],
            env={**os.environ, **THREADS, "MGO_METHOD": mode},
        )
        row = json.loads(data)
        runs.append(row)
        print(
            mode,
            basis,
            n,
            row["seconds"],
            row["results"]["total_Eh"]["affinity_eV"],
            flush=True,
        )
    assert (
        max(
            abs(
                r["results"]["total_Eh"]["affinity_eV"]
                - runs[0]["results"]["total_Eh"]["affinity_eV"]
            )
            for r in runs[:3]
        )
        < 1e-8
    )
    (HERE / "mgo_runs.json").write_text(
        json.dumps(runs, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(build(Path(tmp), HERE / "pullback.rs", rustc_args=("--crate-type=cdylib",)))
