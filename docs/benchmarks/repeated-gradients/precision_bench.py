"""Compare native MPS builds against a 60-digit reference on the same parameter vectors."""

import argparse
import csv
from decimal import Decimal, localcontext
import io
import math
import os
from pathlib import Path
import random
from statistics import median
import subprocess
import sys
import tarfile
import tempfile

import bench
import run  # mixed-boundary build helper imported by bench

HERE = Path(__file__).resolve().parent
REVISION = "ef9b928"
EXPERIMENTS = ("baseline", "compensated", "tighter-qr", "normalized")
TRIALS = 8
# Absolute tolerances for the largest energy and individual gradient error.
# The maxima in the original normalization sweep are in precision-accuracy.csv.
PRODUCTION_LIMITS = {
    2: (Decimal("1e-15"), Decimal("1e-15")),
    8: (Decimal("1.5e-14"), Decimal("1.5e-14")),
    16: (Decimal("2.5e-14"), Decimal("2e-14")),
}


def build_workers(tmp, methods):
    archived = subprocess.check_output(
        ["git", "archive", REVISION, "crates/quantsim_core"], cwd=HERE.parents[2]
    )
    with tarfile.open(fileobj=io.BytesIO(archived)) as archive:
        archive.extractall(tmp, filter="data")
    # Redirect the existing build helper to the isolated sources and Cargo target.
    run.ROOT = tmp
    worker_source = HERE / "mps.rs"
    overlap = tmp / "crates/quantsim_core/src/core/paired_site/reverse/overlap.rs"
    original = overlap.read_bytes()
    chain = tmp / "crates/quantsim_core/examples/sycamore_mps/chain.rs"
    original_chain = chain.read_text()
    for method in methods:
        if method == "production":
            # Use the checkout containing this script, including its actual engine
            # code and locked dependencies. The baseline binary is already built.
            run.ROOT = HERE.parents[2]
        elif method == "compensated":
            subprocess.run(
                ["git", "apply", HERE / "compensated.patch"], cwd=tmp, check=True
            )
        elif method == "tighter-qr":
            overlap.write_bytes(original)
            old = "let cutoff = dim as f64 * f64::EPSILON * r.norm();"
            source = chain.read_text()
            assert source.count(old) == 1
            chain.write_text(
                source.replace(old, "let cutoff = f64::EPSILON * r.norm();").replace(
                    "r: &DMatrix<Complex64>, dim: usize",
                    "r: &DMatrix<Complex64>, _dim: usize",
                )
            )
        elif method == "normalized":
            # The isometric sites leave all norm information in the center.
            needle = "    pub fn columns(&self) -> usize {"
            assert original_chain.count(needle) == 1
            chain.write_text(
                original_chain.replace(
                    needle,
                    "    pub(super) fn squared_norm(&self) -> f64 {\n"
                    "        self.sites[self.center].norm_squared()\n    }\n\n"
                    + needle,
                )
            )
            reverse = overlap.parent.parent / "reverse.rs"
            text = reverse.read_text()
            for before, after in [
                (
                    "let energy = self.constant + overlap::overlap_real(&ket, &dual);",
                    "let norm = ket.squared_norm();\n        let energy = self.constant + overlap::overlap_real(&ket, &dual) / norm;",
                ),
                (
                    "gradient[index] = derivatives[w.site][w.bit];",
                    "gradient[index] = derivatives[w.site][w.bit] / norm;",
                ),
            ]:
                assert text.count(before) == 1
                text = text.replace(before, after)
            reverse.write_text(text)
        folder = tmp / method
        folder.mkdir()
        run.build(folder, worker_source, ("num_complex", "nalgebra"))


def compare(output, weights, methods):
    with (output / "precision-trials.csv").open() as f:
        timings = list(csv.DictReader(f))
    with (output / "precision-accuracy.csv").open("w") as f, localcontext() as ctx:
        ctx.prec = 70
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "wires",
                "method",
                "median_us",
                "peak_mib",
                "max_energy_error",
                "rms_energy_error",
                "max_gradient_error",
                "rms_gradient_error",
            ]
        )
        for n, count in bench.CASES:
            text = subprocess.check_output(
                [
                    sys.executable,
                    HERE / "precision_reference.py",
                    str(n),
                    output / f"angles-{n}.txt",
                    weights if n == 2 else "",
                    "--digits",
                    "60",
                    "--check-shift",
                ],
                text=True,
            )
            reference = [list(map(Decimal, line.split())) for line in text.splitlines()]
            assert len(reference) == count
            for method in methods:
                trace = (output / f"{method}-{n}.txt").read_text()
                errors = []
                for line, row in zip(trace.splitlines(), reference, strict=True):
                    errors.append(
                        [
                            abs(Decimal.from_float(float(x)) - y)
                            for x, y in zip(line.split(), row, strict=True)
                        ]
                    )
                energies = [row[0] for row in errors]
                gradients = [v for row in errors for v in row[1:]]
                if "production" in methods:
                    energy_limit, gradient_limit = (
                        PRODUCTION_LIMITS[n]
                        if method == "production"
                        else (Decimal("2e-13"), Decimal("2e-13"))
                    )
                    if max(energies) > energy_limit or max(gradients) > gradient_limit:
                        raise ValueError(
                            f"{method} at {n} qubits exceeds the 60-digit reference "
                            f"tolerance: max energy error {max(energies):.4e} "
                            f"(limit {energy_limit}), max gradient error "
                            f"{max(gradients):.4e} (limit {gradient_limit})"
                        )
                trials = [
                    r for r in timings if int(r["wires"]) == n and r["method"] == method
                ]
                assert len(trials) == TRIALS

                def rms(values):
                    return (sum(v * v for v in values) / len(values)).sqrt()

                writer.writerow(
                    [
                        n,
                        method,
                        median(float(r["us_per_call"]) for r in trials),
                        max(float(r["peak_rss_mib"]) for r in trials),
                        *[
                            f"{v:.8e}"
                            for v in (
                                max(energies),
                                rms(energies),
                                max(gradients),
                                rms(gradients),
                            )
                        ],
                    ]
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output",
        type=Path,
        help="directory for timings and reference-comparison inputs",
    )
    parser.add_argument(
        "--compare-only",
        action="store_true",
        help="reuse completed timings and scalar outputs",
    )
    parser.add_argument(
        "--production",
        action="store_true",
        help="compare the current checkout's engine with the archived uncorrected engine",
    )
    args = parser.parse_args()
    methods = ("baseline", "production") if args.production else EXPERIMENTS
    args.output.mkdir(parents=True, exist_ok=True)
    os.environ.update(run.limits(1))
    with (HERE.parent / "chemistry-readout/h2_terms.csv").open() as f:
        row = next(r for r in csv.DictReader(f) if r["distance_angstrom"] == "0.75")
    weights = " ".join(row[k] for k in ("I", "Z0", "Z1", "Z0Z1", "X0X1", "Y0Y1"))
    if args.compare_only:
        compare(args.output, weights, methods)
        return
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        build_workers(tmp, methods)
        with (args.output / "precision-trials.csv").open("w") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(
                [
                    "wires",
                    "trial",
                    "method",
                    "points",
                    "repeats",
                    "us_per_call",
                    "peak_rss_mib",
                ]
            )
            for n, points in bench.CASES:
                parameters = 1 if n == 2 else 3 * n
                rng = random.Random(711 + n)
                angles = [
                    [rng.uniform(-math.pi, math.pi) for _ in range(parameters)]
                    for _ in range(points)
                ]
                repeats = 4
                path = tmp / "angles"
                angle_text = "".join(" ".join(map(repr, row)) + "\n" for row in angles)
                (args.output / f"angles-{n}.txt").write_text(angle_text)
                path.write_text(angle_text * repeats)
                # Balance each method across all run positions.
                order = list(methods)
                random.Random(911 + n).shuffle(order)
                for trial in range(TRIALS):
                    for method in order:
                        ns, rss, rows = bench.measure(
                            [
                                tmp / method / "worker",
                                "mps-reverse",
                                str(n),
                                path,
                                weights if n == 2 else "",
                            ]
                        )
                        assert (
                            len(rows) == points * repeats
                            and rows == rows[:points] * repeats
                        )
                        assert all(
                            len(r) == 1 + parameters and all(map(math.isfinite, r))
                            for r in rows
                        )
                        trace = "".join(
                            " ".join(map(repr, r)) + "\n" for r in rows[:points]
                        )
                        saved = args.output / f"{method}-{n}.txt"
                        if trial == 0:
                            saved.write_text(trace)
                        else:
                            assert trace == saved.read_text()
                        writer.writerow(
                            [
                                n,
                                trial + 1,
                                method,
                                points,
                                repeats,
                                ns / (1000 * len(rows)),
                                rss,
                            ]
                        )
                    order = order[1:] + order[:1]
                f.flush()
                print("Completed", n, "qubits", flush=True)
    compare(args.output, weights, methods)


if __name__ == "__main__":
    main()
