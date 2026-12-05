"""Measure shared tensor products on the rejoin and factor-order fixtures."""

import argparse
import csv
import hashlib
from pathlib import Path
import sys
import tempfile

from compare_rejoin import cases, check
from compare_release import run


def order(worker, args, policy, accepted, threads=1, export=None):
    n, kind, _ = args
    cmd = [worker, str(n), kind]
    if export:
        cmd.append(export)
    rows, peak = run(cmd, threads)
    [[seconds]] = rows
    return float(seconds), peak


def compare(workers, ordered, export, writer, counts=(1, 4), rotated=False):
    if ordered:
        fixtures = [(n, str(k), 0) for n in (12, 18, 22) for k in range(4)]
        call = order
        policies = ["fresh"]
    else:
        fixtures = list(cases())
        if rotated:
            fixtures += [(n, "rotated", 8) for n in (16, 18, 20, 22)]
        call = check
        policies = ["fresh", "tight"]
    combined = hashlib.sha256()
    for args in fixtures:
        ref = None
        for _, worker in workers:
            if not ordered:
                check(worker, args, "short", False)
            for t in counts:
                for policy in policies:
                    call(worker, args, policy, True, t, export)
                    if export.stat().st_size <= 16 * (1 << args[0]):
                        raise ValueError(f"incomplete export for {args}")
                    with export.open("rb") as stream:
                        digest = hashlib.file_digest(stream, "sha256").digest()
                    if ref is None:
                        ref = digest
                    if ref != digest:
                        raise ValueError(f"output differs for {args} and {worker}")
        combined.update(ref)
    print(f"{len(fixtures)} cases, {sum(1 << n for n, _, _ in fixtures)} amplitudes, "
          f"{256 * len(fixtures)} shots, SHA-256 {combined.hexdigest()}", file=sys.stderr)
    for trial in range(5):
        direction = 1 if trial % 2 else -1
        for args in fixtures[::direction]:
            for t in counts[::direction]:
                for policy in policies[::direction]:
                    for name, worker in workers[::direction]:
                        seconds, peak = call(worker, args, policy, True, t)
                        writer.writerow([trial, *args, t, policy, name, seconds, peak])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("--order", action="store_true", help="compare tensor_order instead of rejoin_capacity")
    p.add_argument("--workers", type=int, nargs="+", default=[1, 4])
    p.add_argument("--rotated", action="store_true", help="add fully populated CZ release controls")
    args = p.parse_args()
    if args.rotated and args.order:
        p.error("--rotated uses rejoin_capacity cases")
    if min(args.workers) < 1:
        p.error("worker counts must be positive")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["trial", "n", "kind", "extra", "workers", "policy", "build",
                     "seconds", "peak_MiB"])
    with tempfile.TemporaryDirectory() as folder:
        compare([("base", args.base.resolve()), ("final", args.candidate.resolve())],
                args.order, Path(folder) / "export", writer, args.workers, args.rotated)
