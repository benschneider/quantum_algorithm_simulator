"""Compare dense-prefix handoffs on the seed-53 mixed-boundary workload."""

import argparse
import csv
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile

from run import HERE, PROBES, TRIALS, build, fixture


def measure(args):
    with subprocess.Popen(list(map(str, args)), stdout=subprocess.PIPE, text=True) as p:
        _, status, usage = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
        if p.returncode:
            raise RuntimeError(f"benchmark worker exited {p.returncode} for {args}")
        times = p.stdout.read().strip().split(",")
    peak_mib = usage.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)
    return *times, f"{peak_mib:.3f}"


def save(path, header, rows):
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def main(out, checks_only):
    import numpy as np

    out.mkdir(parents=True, exist_ok=True)
    modes = ["grouped", "dense", "scalar", "affine", "quadratic"]
    seed = 53
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        worker = build(folder, HERE / "bulk_handoff.rs", ("num_complex",))
        trials, checks = [], []
        for n in (18, 22):
            ops = fixture(n, seed, "mixed")
            depth = len(fixture(n, seed, "terminal"))
            path, addresses, dest = (folder / p for p in ("gates", "addresses", "out"))
            path.write_text("\n".join(ops))
            probes = random.Random(737 + n).sample(range(1, 2**n - 1), PROBES - 2)
            addresses.write_text("\n".join(map(str, [0, 2**n - 1, *probes])))
            if not checks_only:
                subprocess.run(
                    [
                        sys.executable,
                        HERE / "run.py",
                        "worker",
                        str(n),
                        path,
                        addresses,
                        dest,
                    ],
                    check=True,
                )
                ref = np.fromfile(dest, "<c16")
                for trial in range(1, TRIALS + 1):
                    order = modes.copy()
                    random.Random(953 + trial).shuffle(order)
                    for mode in order:
                        total, prep, expansion, rss = measure(
                            [worker, n, path, depth, mode, addresses, dest]
                        )
                        actual = np.fromfile(dest, "<c16")
                        assert actual.size == ref.size == PROBES
                        error = np.max(np.abs(actual - ref))
                        assert np.isfinite(error) and error < 1e-7, (n, mode, error)
                        trials.append(
                            (
                                n,
                                seed,
                                len(ops),
                                depth,
                                trial,
                                mode,
                                total,
                                prep,
                                expansion,
                                rss,
                                f"{error:.9g}",
                            )
                        )
                    print(f"{n} qubits, trial {trial}/{TRIALS}", flush=True)
            result = subprocess.run(
                [worker, str(n), path, str(depth), "verify"],
                capture_output=True,
                text=True,
                check=True,
            )
            for row in csv.reader(result.stdout.splitlines()):
                checks.append((n, seed, *row))
                print(f"{n} qubits, {row}", flush=True)
        if trials:
            save(
                out / "bulk-handoff-trials.csv",
                "qubits seed gates prefix_gates trial method total_ms prep_ms export_ms peak_rss_mib qulacs_max_error_256",
                trials,
            )
        save(
            out / "bulk-handoff-checks.csv",
            "qubits seed method vector_length prefix_mismatches prefix_bit_mismatches prefix_max_abs_error final_mismatches final_bit_mismatches final_max_abs_error shot_seed ordered_shots_matched shots grouped_ordered_shots_matched",
            checks,
        )
        assert len(checks) == 4


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, nargs="?", default=HERE)
    parser.add_argument("--checks-only", action="store_true")
    args = parser.parse_args()
    main(args.out, args.checks_only)
