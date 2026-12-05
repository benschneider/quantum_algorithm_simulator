"""Admission, exact-output and resource comparison of rejoin_capacity binaries."""

import argparse
import csv
import hashlib
from pathlib import Path
import sys
import tempfile

from compare_release import run


def cases():
    for n in (12, 18):
        for kind in ("zero", "one", "plus", "three"):
            for extra in (1, 2, 8):
                yield n, kind, extra
    for kind, extra in (("zero", 1), ("zero", 8), ("plus", 8), ("three", 8)):
        yield 22, kind, extra


def check(worker, args, policy, accepted, threads=1, export=None):
    cmd = [worker, *map(str, args), policy]
    if export:
        cmd.append(export)
    rows, peak = run(cmd, threads)
    [row] = rows
    if row[0] != ("ok" if accepted else "denied"):
        raise ValueError(f"unexpected result for {cmd}: {row}")
    return (float(row[1]), peak) if accepted else None


def compare(base, final, export, writer):
    variants = [("base", base, "fresh"), ("final", final, "fresh"),
                ("final", final, "tight")]
    combined = hashlib.sha256()
    count = amplitudes = 0
    for args in cases():
        n, kind, extra = args
        check(base, args, "tight", False)
        for worker in (base, final):
            check(worker, args, "short", False)
        if kind != "three":
            check(base, args, "legacy-short", False)
            check(base, args, "legacy", True)
        ref = None
        for threads in (1, 4):
            for _, worker, policy in variants:
                check(worker, args, policy, True, threads, export)
                if export.stat().st_size <= 16 * (1 << n):
                    raise ValueError(f"incomplete export for {args}")
                with export.open("rb") as stream:
                    digest = hashlib.file_digest(stream, "sha256").digest()
                if ref is None:
                    ref = digest
                if digest != ref:
                    raise ValueError(f"output differs for {worker}, {args}, {policy}, {threads}")
        combined.update(ref)
        count += 1
        amplitudes += 1 << n
    print(f"{count} cases, {amplitudes} amplitudes, {256 * count} shots, "
          f"combined SHA-256 {combined.hexdigest()}", file=sys.stderr)
    for trial in range(5):
        order = 1 if trial % 2 else -1
        for args in list(cases())[::order]:
            for threads in (1, 4)[::order]:
                for name, worker, policy in variants[::order]:
                    seconds, peak = check(worker, args, policy, True, threads)
                    writer.writerow([trial, *args, threads, name, policy, seconds, peak])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["trial", "n", "kind", "extra", "workers", "build", "policy",
                     "seconds", "peak_MiB"])
    with tempfile.TemporaryDirectory() as folder:
        compare(args.baseline.resolve(), args.candidate.resolve(),
                Path(folder) / "export", writer)
