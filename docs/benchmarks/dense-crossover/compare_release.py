"""Compare native release_wire or release_position binaries on macOS or Linux."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def run(cmd, threads):
    env = dict(os.environ, RAYON_NUM_THREADS=str(threads))
    with subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE, text=True) as proc:
        rows = list(csv.reader(proc.stdout))
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
        if proc.returncode:
            raise subprocess.CalledProcessError(proc.returncode, cmd)
    peak = usage.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)
    return rows, peak


def cases(layout):
    if layout == "position":
        return [
            [str(n), str(bit), kind, tight]
            for n in (12, 16, 18)
            for bit in (0, 2, n // 2, n - 1)
            for kind in ("zero", "one", "plus")
            for tight in ("false", "true")
        ]
    widths = (9, 12, 16, 18) if layout == "original" else (12, 16, 18)
    return [
        [str(n), str(case), attached]
        for n in widths
        for case in (["false", "true"] if layout == "original" else [1, 4, 5, 8, n - 2])
        for attached in ("true", "false")
    ]


def check_budgets(export, expected):
    with export.open("rb") as source:
        for n, bit, kind, _ in expected[::2]:
            size = 16 * (1 << int(n))
            states = [(source.read(size), source.readline()) for _ in range(2)]
            if (len(states[0][0]) != size or not states[0][1].endswith(b"\n")
                    or states[0] != states[1]):
                raise ValueError(f"budget changed output for {n}, {bit}, {kind}")
        if source.read(1):
            raise ValueError("unexpected trailing results")


def compare(workers, folder, writer, positions=False):
    export = folder / "outputs"
    layouts = ["position"] if positions else ["original", "spread", "reverse"]
    for layout in layouts:
        expected = cases(layout)
        ref = None
        for trial in range(-1, 4):
            order = 1 if trial % 2 == 0 else -1
            for t in (1, 4)[::order]:
                for name, worker in workers[::order]:
                    cmd = [worker] + ([layout] if layout in ("spread", "reverse") else [])
                    if trial < 0:
                        cmd.append(export)
                    rows, peak = run(cmd, t)
                    if [r[:-1] for r in rows] != expected:
                        raise ValueError(f"unexpected rows for {layout} from {worker}")
                    if trial < 0:
                        if export.stat().st_size <= 16 * sum(2**int(r[0]) for r in rows):
                            raise ValueError("incomplete export")
                        if positions:
                            check_budgets(export, expected)
                        with export.open("rb") as f:
                            digest = hashlib.file_digest(f, "sha256").hexdigest()
                        if ref is None:
                            ref = digest
                        if ref != digest:
                            raise ValueError(f"{layout} differs for {name} with {t} threads")
                    else:
                        writer.writerows([layout, trial, t, name, peak, *r] for r in rows)
        print(f"{layout} verified SHA-256 {ref}", file=sys.stderr)


def compare_memory(workers, folder, writer):
    export = folder / "outputs"
    ref = None
    writer.writerow(["trial", "workers", "policy", "build", "seconds", "peak_MiB"])
    for trial in range(-1, 5):
        order = 1 if trial % 2 else -1
        for policy in ("fresh", "tight")[::order]:
            for t in (1, 4)[::order]:
                for name, worker in workers[::order]:
                    cmd = [worker, "--memory", policy]
                    if trial < 0:
                        cmd.append(export)
                    rows, peak = run(cmd, t)
                    [[seconds]] = rows
                    if trial < 0:
                        if export.stat().st_size <= 16 * 2**22:
                            raise ValueError("incomplete export")
                        with export.open("rb") as f:
                            digest = hashlib.file_digest(f, "sha256").hexdigest()
                        if ref is None:
                            ref = digest
                        if ref != digest:
                            raise ValueError(f"{policy} differs for {name} with {t} threads")
                    else:
                        writer.writerow([trial, t, policy, name, float(seconds), peak])
    print(f"memory verified SHA-256 {ref}", file=sys.stderr)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("baseline", type=Path)
    p.add_argument("candidate", type=Path)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--memory", action="store_true", help="22-wire memory control")
    mode.add_argument("--positions", action="store_true", help="use release_position fixtures")
    args = p.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    workers = [("base", args.baseline.resolve()), ("final", args.candidate.resolve())]
    with tempfile.TemporaryDirectory() as folder:
        if args.memory:
            compare_memory(workers, Path(folder), writer)
        else:
            fields = ["bit", "state", "tight"] if args.positions else ["offset_or_rotations", "attached"]
            writer.writerow(["layout", "trial", "workers", "build", "family_peak_MiB",
                             "n", *fields, "seconds"])
            compare(workers, Path(folder), writer, args.positions)
