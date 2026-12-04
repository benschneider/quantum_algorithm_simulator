"""Compare canonical MPS cuts and the production reverse pass on the same Ising objective."""

import argparse
import csv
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

import mpmath as mp

import bench
import run

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = "3eda01c"
METHODS = ("canonical", "one-cut-left", "midpoint", "quarter-cutoff", "production")
TRIALS = 10
REPEATS = 4


def build_worker(folder, method):
    destination = folder / method
    destination.mkdir(exist_ok=True)
    run.ROOT = ROOT if method == "production" else folder / "baseline"
    return run.build(destination, HERE / "mps.rs", ("num_complex", "nalgebra"))


def build_baselines(folder):
    baseline = folder / "baseline"
    baseline.mkdir(exist_ok=True)
    data = subprocess.check_output(
        ["git", "archive", BASE, "crates/quantsim_core"], cwd=ROOT
    )
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        archive.extractall(baseline, filter="data")
    path = baseline / "crates/quantsim_core/examples/sycamore_mps/chain.rs"
    original = path.read_text()
    sweep = "        state.move_center(columns - 1);"
    cutoff = "let cutoff = dim as f64 * f64::EPSILON * r.norm();"
    assert original.count(sweep) == original.count(cutoff) == 1
    for method in METHODS[:-1]:
        source = original
        if method in ("one-cut-left", "midpoint"):
            target = (
                "columns.saturating_sub(2)"
                if method == "one-cut-left"
                else "columns / 2"
            )
            # Form the left isometries towards the target. The remaining raw
            # tensors must be right-canonicalized too before the norm is read.
            source = original.replace(
                sweep,
                f"""        let target = {target};
        state.move_center(target);
        for i in (target + 1..columns).rev() {{
            Self::shift_left(&mut state.sites, i);
        }}""",
            )
        elif method == "quarter-cutoff":
            source = original.replace(
                cutoff, cutoff.replace("dim as f64", "0.25 * dim as f64")
            )
        path.write_text(source)
        build_worker(folder, method)


def zero_reference(n):
    # Ry' at zero creates |1_q>/2. The following phases add, and CZ has
    # eigenvalue +1 on single excitations. The bra derivative supplies the 2.
    return [mp.mpf(1 - n)] + [
        mp.mpf(-0.7)
        * mp.cos(mp.fsum(mp.mpf(0.27 + 0.07 * q + 0.11 * k) for k in range(layer, 3)))
        for layer in range(3)
        for q in range(n)
    ]


def check_controls(folder):
    n = 8
    rng = random.Random(52019)
    points = [
        [0.0] * 24,
        [1.0e-12] + [0.0] * 23,
        [rng.uniform(-1.0, 1.0) for _ in range(24)],
    ]
    path = folder / "control-angles"
    path.write_text("".join(" ".join(map(repr, point)) + "\n" for point in points))
    text = subprocess.check_output(
        [
            sys.executable,
            HERE / "precision_reference.py",
            str(n),
            path,
            "",
            "--digits",
            "60",
            "--check-shift",
        ],
        text=True,
    )
    oracle = [list(map(mp.mpf, row.split())) for row in text.splitlines()]
    assert max(
        abs(a - b) for a, b in zip(oracle[0], zero_reference(n), strict=True)
    ) < mp.mpf("1e-56")
    for method in METHODS:
        _, _, rows = bench.measure(
            [folder / method / "worker", "mps-reverse", str(n), path, ""]
        )
        errors = [
            abs(mp.mpf(value) - target)
            for row, ref in zip(rows, oracle, strict=True)
            for value, target in zip(row, ref, strict=True)
        ]
        assert all(e < mp.mpf("4e-14") for e in errors), (method, max(errors))
        if method == "canonical":
            canonical = rows
        if method == "production":
            assert rows[2] == canonical[2], "fully active control changed"


def save(path, rows):
    with path.open("w") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def measure(folder, output):
    mp.mp.dps = 60
    check_controls(folder)
    trials = []
    summaries = []
    for n in (128, 512):
        ref = zero_reference(n)
        rows_by_method = {}
        path = folder / "angles"
        path.write_text((" ".join(["0"] * (3 * n)) + "\n") * REPEATS)
        for trial in range(TRIALS):
            # Each method occupies each run position twice across ten trials.
            offset = trial % len(METHODS)
            for method in METHODS[offset:] + METHODS[:offset]:
                ns, rss, rows = bench.measure(
                    [folder / method / "worker", "mps-reverse", str(n), path, ""]
                )
                row = rows_by_method.setdefault(method, rows[0])
                assert rows == [row] * REPEATS and all(map(math.isfinite, row))
                trials.append(
                    dict(
                        wires=n,
                        method=method,
                        trial=trial + 1,
                        calls=REPEATS,
                        us_per_call=ns / (1000 * REPEATS),
                        peak_rss_mib=rss,
                    )
                )
        for method, row in rows_by_method.items():
            energy_error, *errors = [
                abs(mp.mpf(value) - target)
                for value, target in zip(row, ref, strict=True)
            ]
            peak = max(errors)
            limit = mp.mpf("2e-15") if method == "production" else mp.mpf("1e-10")
            assert energy_error < mp.mpf("1e-10") and peak < limit, (
                n,
                method,
                energy_error,
                peak,
            )
            times = [t for t in trials if t["wires"] == n and t["method"] == method]
            rms = mp.sqrt(mp.fsum(e * e for e in errors) / len(errors))
            j = errors.index(peak)
            summaries.append(
                dict(
                    wires=n,
                    method=method,
                    gradient_components=len(errors),
                    median_us_per_call=median(t["us_per_call"] for t in times),
                    max_peak_rss_mib=max(t["peak_rss_mib"] for t in times),
                    abs_energy_error=mp.nstr(energy_error, 9),
                    max_abs_gradient_error=mp.nstr(peak, 9),
                    rms_gradient_error=mp.nstr(rms, 9),
                    worst_layer=j // n,
                    worst_wire=j % n,
                )
            )
    output.mkdir(parents=True, exist_ok=True)
    save(output / "zero-angle-cut-trials.csv", trials)
    save(output / "zero-angle-cut-accuracy.csv", summaries)


def measure_first(folder, output):
    n = 512
    mp.mp.dps = 60
    ref = zero_reference(n)
    path = folder / "first-angle"
    path.write_text(" ".join(["0"] * (3 * n)) + "\n")
    methods = ["canonical", "production"]
    trials = []
    for trial in range(TRIALS):
        for method in methods:
            ns, rss, (row,) = bench.measure(
                [folder / method / "worker", "mps-first", str(n), path, ""]
            )
            energy_error, *errors = [
                abs(mp.mpf(v) - target) for v, target in zip(row, ref, strict=True)
            ]
            maximum = max(errors)
            limit = mp.mpf("2e-15") if method == "production" else mp.mpf("1e-12")
            assert energy_error == 0 and maximum < limit
            trials.append(
                dict(
                    wires=n,
                    method=method,
                    trial=trial + 1,
                    plan_and_first_eval_us=ns / 1000,
                    peak_rss_mib=rss,
                    max_abs_gradient_error=mp.nstr(maximum, 9),
                )
            )
        methods.reverse()
    save(output / "zero-angle-first-call.csv", trials)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    os.environ.update(run.limits(1))
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        build_baselines(folder)
        build_worker(folder, "production")
        measure(folder, args.output)
        measure_first(folder, args.output)


if __name__ == "__main__":
    main()
