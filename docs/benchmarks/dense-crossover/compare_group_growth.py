"""Fresh-process comparison of large joins with and without growing the donor."""

import csv
import hashlib
from itertools import permutations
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
    compile_worker(folder, HERE / "group_growth.rs", ("libc",))
    trace = folder / "trace"
    trace.mkdir(exist_ok=True)
    compile_worker(trace, HERE / "trace_group_allocations.rs", ("libc",))


def cases():
    for n in (18, 20, 22):
        for family in (
            "chain",
            "pairs",
            "triple",
            "balanced",
            "offset",
            "split",
            "three",
            "return",
            "independent",
            "real",
            "mixed",
        ):
            yield n, family
    yield 19, "chain"
    yield 24, "chain"
    yield 24, "pairs"


def compare(before, after, original=None):
    builds = [("before", before), ("after", after)]
    if original is not None:
        builds.insert(0, ("original", original))
    assert len({p.read_bytes() for _, p in builds}) == len(builds)
    # With three builds, each occupies each position twice in timed rounds.
    # Keep the original two-way schedule for replay of earlier comparisons.
    orders = (
        [builds, *permutations(builds)]
        if original is not None
        else [builds, builds[::-1], builds, builds[::-1], builds]
    )
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ("round", "width", "family", "threads", "build", "ms", "rss", "group", "hash")
    )
    reference = {}
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "export"
        for i, order in enumerate(orders):
            direction = 1 if i % 2 == 0 else -1
            for n, family in list(cases())[::direction]:
                for count in (1, 4, 8)[::direction]:
                    for tag, worker in order:
                        args = [worker, str(n), family]
                        if i == 0:
                            args.append(path)
                        out = subprocess.check_output(
                            args,
                            env={**os.environ, "RAYON_NUM_THREADS": str(count)},
                            text=True,
                        )
                        ms, rss, group = out.strip().split(",")
                        digest = ""
                        if i == 0:
                            assert path.stat().st_size > 16 * 2**n * (
                                3 if family == "independent" else 1
                            )
                            with path.open("rb") as f:
                                digest = hashlib.file_digest(f, "sha256").hexdigest()
                            assert reference.setdefault(
                                (n, family), (digest, group)
                            ) == (digest, group)
                        writer.writerow(
                            (i, n, family, count, tag, ms, rss, group, digest)
                        )
                        sys.stdout.flush()


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(Path(sys.argv[2]).resolve())
    else:
        compare(*map(Path, sys.argv[1:]))
