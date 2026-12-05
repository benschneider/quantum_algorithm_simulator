"""Matched packed-real comparison. Each build directory holds runs, h2 and profile workers."""

import csv
import hashlib
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
H2 = HERE.parent / "chemistry-readout"


def build(folder):
    sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
    from run import build as compile_worker

    for name, source in (
        ("runs", HERE / "real_runs.rs"),
        ("h2", H2 / "trial_worker.rs"),
        ("profile", HERE / "profile_mass.rs"),
    ):
        dest = folder / name
        dest.mkdir(exist_ok=True, parents=True)
        compile_worker(dest, source)


def run(args, threads):
    return subprocess.check_output(
        args,
        text=True,
        env={
            **os.environ,
            "RAYON_NUM_THREADS": str(threads),
            "H2_LOAD": "1",
            "H2_INTEGRALS": "bounded",
        },
    )


def compare(before, after, out, h2_rounds=2):
    if h2_rounds < 1:
        raise ValueError("expected a positive number of H₂ rounds")
    builds = [("before", before), ("after", after)]
    for name in ("runs", "h2", "profile"):
        assert (before / name / "worker").read_bytes() != (
            after / name / "worker"
        ).read_bytes()
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "export"
        angles = Path(tmp) / "angles"
        run([sys.executable, H2 / "capture_trial.py", before / "h2/worker", angles], 1)
        ref = None
        with (
            (out / "real-runs.csv").open("w") as f,
            (out / "real-runs-profile.csv").open("w") as p,
        ):
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(
                [
                    "round",
                    "build",
                    "threads",
                    "width",
                    "seed",
                    "family",
                    "evolution_ms",
                    "batch_digest",
                ]
            )
            profile = csv.writer(p, lineterminator="\n")
            profile.writerow(["round", "build", "call_ms"])
            for i in range(4):
                for key, folder in builds[:: 1 if i % 2 == 0 else -1]:
                    profile.writerow(
                        [i, key, float(run([folder / "profile/worker", angles, "40"], 1))]
                    )
                    for n in (1, 4) if i % 2 == 0 else (4, 1):
                        rows = run([folder / "runs/worker", binary], n)
                        data = binary.read_bytes()
                        if ref is None:
                            ref = data
                        assert data == ref
                        digest = hashlib.sha256(data).hexdigest()
                        for row in csv.reader(io.StringIO(rows)):
                            writer.writerow([i, key, n, *row, digest])
                        f.flush()
        with (out / "real-runs-h2.csv").open("w") as f:
            writer = None
            for i in range(h2_rounds):
                for key, folder in builds[:: 1 if i % 2 == 0 else -1]:
                    counts = ["1", "3", "5", "9"]
                    if i % 2:
                        counts.reverse()
                    rows = run(
                        [sys.executable, H2 / "trial_sweep.py", folder / "h2", *counts],
                        1,
                    )
                    for row in csv.DictReader(io.StringIO(rows)):
                        row = {"round": i, "build": key, **row}
                        if writer is None:
                            writer = csv.DictWriter(
                                f, fieldnames=row, lineterminator="\n"
                            )
                            writer.writeheader()
                        writer.writerow(row)
                    f.flush()


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(Path(sys.argv[2]).resolve())
    else:
        rounds = int(os.environ.get("H2_ROUNDS", "2"))
        compare(*(Path(x).resolve() for x in sys.argv[1:]), h2_rounds=rounds)
