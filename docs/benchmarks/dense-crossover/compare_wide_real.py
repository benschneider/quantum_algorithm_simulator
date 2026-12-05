"""Worker scaling through the grouped normalization cutoff."""

import csv
import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def build(folder):
    sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
    from run import build as compile_worker

    folder.mkdir(exist_ok=True, parents=True)
    compile_worker(folder, HERE / "wide_real_runs.rs", ("libc",))


def fixtures():
    for n in (15, 16, 17, 18, 20, 22):
        families = ["real"]
        if n in (16, 20):
            families += ["mixed", "phase", "negative", "short", "relabel"]
        for family in families:
            for seed in (53, 197, 311) if n <= 18 else (311,):
                yield n, family, seed


def compare(before, after, suite=None):
    cases = list(fixtures())
    workers = (1, 2, 4, 8)
    if suite == "--crossover":
        cases = [(n, "real", seed) for n in (18, 19, 20) for seed in (53, 197, 311)]
        workers = (4, 8)
    elif suite == "--tiles":
        cases = [
            (n, f, seed)
            for n in (16, 17, 18)
            for f in ("real", "mixed", "exchange", "matrix", "coupled")
            for seed in (53, 197, 311)
        ] + [(n, f, 311) for n in (15, 20, 22) for f in ("real", "mixed")]
        workers = (4, 8)
    elif suite == "--pools":
        cases = [(n, f, 311) for n in (16, 17, 18) for f in ("real", "mixed")]
        workers = (1, 2, 3, 5, 6, 7, 12, 16)
    elif suite == "--large-real":
        cases = [(n, "real", seed) for n in (20, 22) for seed in (53, 197, 311)]
    elif suite == "--real-zeros":
        cases = [
            (n, f, seed)
            for n in (9, 10, 12, 15, 16)
            for f in ("real", "mixed", "phase", "relabel", "negative", "short")
            for seed in ((53, 197, 311) if f in ("real", "negative") else (311,))
        ]
    elif suite == "--early-pool":
        cases = [
            (n, family, seed)
            for n in (14, 15, 16)
            for family in ("real", "mixed", "matrix", "exchange", "coupled", "negative")
            for seed in ((53, 197, 311) if n == 15 else (311,))
        ] + [(15, f"tail{k}", 311) for k in (0, 1, 2, 8)]
        workers = (1, 2, 3, 4, 5, 8)
    elif suite == "--small-matrix":
        cases = [
            (n, family, seed)
            for n in (8, 9, 10, 11, 12, 13, 14, 15, 16)
            for family in ("real", "mixed", "matrix", "exchange", "coupled")
            for seed in (53, 197, 311)
        ]
        workers = (1, 4)
    assert before.read_bytes() != after.read_bytes()
    builds = [("before", before), ("after", after)]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "round",
            "width",
            "family",
            "seed",
            "workers",
            "build",
            "ms",
            "peak_MiB",
            "largest",
            "digest",
        ]
    )
    refs = {}
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "values"
        for i in range(4):
            order = -1 if i % 2 else 1
            for case in cases[::order]:
                n, family, seed = case
                reps = 3 if n <= 18 else 1 if n <= 20 else 0
                if suite in ("--small-matrix", "--real-zeros") and n <= 12:
                    reps = 16
                for t in workers[::order]:
                    for name, worker in builds[::order]:
                        args = [worker, str(n), family, str(seed), str(reps)]
                        if i == 0:
                            args.append(output)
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
                        if i == 0:
                            assert output.stat().st_size > 16 * 2**n
                            with output.open("rb") as f:
                                digest = hashlib.file_digest(f, "sha256").hexdigest()
                            assert refs.setdefault(case, digest) == digest, (
                                case,
                                t,
                                name,
                            )
                        writer.writerow([i, *case, t, name, *row, digest])
                        sys.stdout.flush()


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(Path(sys.argv[2]).resolve())
    else:
        flag = sys.argv[3:]
        if flag not in ([], ["--crossover"], ["--tiles"], ["--pools"], ["--large-real"], ["--small-matrix"], ["--early-pool"], ["--real-zeros"]):
            raise ValueError(
                "expected two worker paths and optional --crossover, --tiles, --pools, --large-real, --small-matrix, --early-pool or --real-zeros"
            )
        compare(*[Path(x).resolve() for x in sys.argv[1:3]], *flag)
