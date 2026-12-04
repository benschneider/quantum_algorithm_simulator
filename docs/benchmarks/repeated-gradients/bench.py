"""Benchmark one complete energy and gradient vector per changed parameter point."""

import argparse
import csv
from decimal import Decimal, localcontext
import math
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
from run import build, limits  # noqa: E402

CASES = [(2, 256), (8, 24), (16, 12)]
METHODS = ("mps-shift", "mps-reverse", "dense-shift", "dense-adjoint")


def measure(cmd):
    with (
        tempfile.TemporaryFile(mode="w+") as stdout,
        tempfile.TemporaryFile(mode="w+") as stderr,
    ):
        with subprocess.Popen(cmd, stdout=stdout, stderr=stderr) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
            if proc.returncode:
                stderr.seek(0)
                raise RuntimeError(
                    f"{cmd[0]} exited with {proc.returncode}: {stderr.read()}"
                )
        stdout.seek(0)
        elapsed, *rows = stdout.read().splitlines()
    return (
        int(elapsed),
        usage.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024),
        [list(map(float, row.split())) for row in rows],
    )


def max_errors(rows, reference):
    energies = (abs(a[0] - b[0]) for a, b in zip(rows, reference, strict=True))
    components = (
        abs(v - w)
        for a, b in zip(rows, reference, strict=True)
        for v, w in zip(a[1:], b[1:], strict=True)
    )
    return max(energies), max(components)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--trials", type=int, default=5)
    parser.add_argument(
        "--reference-python",
        help="also verify against the 60-digit reference using this Python with NumPy and mpmath",
    )
    args = parser.parse_args()
    assert args.trials > 0
    with (HERE.parent / "chemistry-readout/h2_terms.csv").open() as file:
        coeffs = next(
            r for r in csv.DictReader(file) if r["distance_angstrom"] == "0.75"
        )
    weights = " ".join(coeffs[k] for k in ("I", "Z0", "Z1", "Z0Z1", "X0X1", "Y0Y1"))
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        worker = build(folder, HERE / "mps.rs", ("num_complex", "nalgebra"))
        for n, count in CASES:
            p = 1 if n == 2 else 3 * n
            rng = random.Random(711 + n)
            points = [
                [rng.uniform(-math.pi, math.pi) for _ in range(p)] for _ in range(count)
            ]
            path = folder / "angles"
            path.write_text("".join(" ".join(map(repr, row)) + "\n" for row in points))
            if args.reference_python:
                text = subprocess.check_output(
                    [
                        args.reference_python,
                        HERE / "precision_reference.py",
                        str(n),
                        path,
                        weights if n == 2 else "",
                        "--digits",
                        "60",
                        "--check-shift",
                    ],
                    text=True,
                )
                reference = [
                    list(map(Decimal, line.split())) for line in text.splitlines()
                ]
            for trial in range(args.trials):
                methods = list(METHODS)
                random.Random(421 + 11 * n + trial).shuffle(methods)
                runs = {}
                for method in methods:
                    cmd = (
                        [str(worker), method]
                        if method.startswith("mps-")
                        else [
                            sys.executable,
                            str(HERE / "dense.py"),
                            method.split("-")[1],
                        ]
                    )
                    runs[method] = measure(
                        cmd + [str(n), str(path), weights if n == 2 else ""]
                    )
                for _, _, rows in runs.values():
                    assert len(rows) == count
                    assert all(
                        len(row) == p + 1 and all(map(math.isfinite, row))
                        for row in rows
                    )
                for method, (ns, rss, rows) in runs.items():
                    extra = {}
                    if args.reference_python:
                        with localcontext() as ctx:
                            ctx.prec = 70
                            exact_values = [
                                [Decimal.from_float(x) for x in row] for row in rows
                            ]
                            e, g = max_errors(exact_values, reference)
                        assert max(e, g) < Decimal("2e-13"), (method, n, e, g)
                        extra = dict(
                            max_energy_error_vs_60_digits=f"{e:.8e}",
                            max_gradient_error_vs_60_digits=f"{g:.8e}",
                        )
                    dense_errors = max_errors(rows, runs["dense-adjoint"][2])
                    shift_errors = max_errors(rows, runs["mps-shift"][2])
                    assert max(*dense_errors, *shift_errors) < 1e-10, (
                        method,
                        n,
                        dense_errors,
                        shift_errors,
                    )
                    results.append(
                        dict(
                            wires=n,
                            parameters=p,
                            points=count,
                            trial=trial + 1,
                            method=method,
                            sweep_ns=ns,
                            us_per_call=ns / (1000 * count),
                            peak_rss_mib=rss,
                            max_energy_error=dense_errors[0],
                            max_gradient_error=dense_errors[1],
                            max_energy_error_vs_mps_shift=shift_errors[0],
                            max_gradient_error_vs_mps_shift=shift_errors[1],
                            **extra,
                        )
                    )
            for method in METHODS:
                group = [
                    r for r in results if r["wires"] == n and r["method"] == method
                ]
                print(
                    n,
                    method,
                    "us/call",
                    statistics.median(r["us_per_call"] for r in group),
                    "peak MiB",
                    max(r["peak_rss_mib"] for r in group),
                    flush=True,
                )
    with args.results.open("w") as out:
        writer = csv.DictWriter(out, list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    os.environ.update(limits(1))
    main()
