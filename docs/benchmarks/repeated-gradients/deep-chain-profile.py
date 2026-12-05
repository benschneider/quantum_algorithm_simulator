"""Replay stage timings on the pinned 128-qubit chain, before or after environment reuse."""

import argparse
import csv
import io
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PIN = "d845f84b150b0a7d096fb2b8d5bc91bc35867d02"


def write_stages(writer, circuit, threads, rows):
    # The pinned worker warms the first binding once, then times both bindings.
    bindings = [("warmup", 0), ("reused", 0), ("reused", 1)]
    for seq, phase, stage, calls, ns in csv.reader(rows.splitlines()):
        mode, binding = bindings[int(seq)]
        writer.writerow(
            [circuit, mode, binding, threads, phase, stage, int(calls), int(ns)]
        )


def profile(work, output, post):
    archive = subprocess.check_output(
        [
            "git",
            "archive",
            PIN,
            "crates/quantsim_core",
            "docs/benchmarks/repeated-gradients",
            "docs/benchmarks/mixed-boundary",
        ],
        cwd=ROOT,
    )
    with tarfile.open(fileobj=io.BytesIO(archive)) as source:
        source.extractall(work, filter="data")
    subprocess.run(
        ["git", "apply", HERE / "deep-chain-profile.patch"], cwd=work, check=True
    )

    if post:
        subprocess.run(
            ["git", "apply", HERE / "deep-chain-profile-post.patch"],
            cwd=work,
            check=True,
        )

    harness = work / "docs/benchmarks/repeated-gradients"
    sys.path.insert(0, str(harness))
    import wide_gradient_sweep as sweep

    sweep.run.ROOT = work
    os.environ.update(sweep.run.limits(1))
    fixture = sweep.fixture(128, 8, False)
    gates, angles = work / "gates", work / "angles"
    sweep.write_fixture(fixture, gates)
    sweep.points_file(angles, fixture.points)
    worker = sweep.run.build(
        work,
        harness / "mixed_gradient_worker.rs",
        ("num_complex", "nalgebra"),
        rustc_args=["--cfg", "current"],
    )
    routes = subprocess.check_output([worker, "method", gates, angles], text=True)
    assert routes.splitlines() == ["canonical-mps"] * 2
    with output.open("w", newline="") as csv_file:
        writer = csv.writer(csv_file, lineterminator="\n")
        writer.writerow(
            [
                "circuit",
                "mode",
                "binding",
                "threads",
                "phase",
                "stage",
                "calls",
                "elapsed_ns",
            ]
        )
        for threads in (1, 8) if post else (1,):
            result = subprocess.run(
                [worker, "reused", gates, angles],
                capture_output=True,
                check=True,
                text=True,
                env=dict(os.environ, RAYON_NUM_THREADS=str(threads)),
            )
            _, *values = result.stdout.splitlines()
            assert len(values) == 2 and all(len(row.split()) == 1025 for row in values)
            write_stages(writer, fixture.name, threads, result.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--post",
        action="store_true",
        help="replay the environment cache at 1 and 8 threads",
    )
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        profile(Path(folder), args.output, args.post)
