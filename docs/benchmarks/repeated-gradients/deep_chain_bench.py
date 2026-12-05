"""Replay the two public deep-chain bindings against the pinned canonical MPS."""

import argparse
from hashlib import sha256
import io
import math
import os
from pathlib import Path
import struct
import subprocess
import sys
import tarfile
import tempfile

import bench
import run
from mixed_circuits import write_fixture
from tuned_gradient_sweep import bit_identical, route
from wide_gradient_sweep import fixture, points_file
from zero_angle_cuts import HERE, ROOT, save

BASELINE = "d845f84b150b0a7d096fb2b8d5bc91bc35867d02"
CONFIGS = [("baseline", 1), *(("candidate", n) for n in (1, 2, 4, 8))]


def build_worker(work, version):
    dest = work / version
    dest.mkdir()
    source = ROOT
    if version == "baseline":
        source = dest / "pinned"
        packed = subprocess.check_output(
            ["git", "archive", BASELINE, "crates/quantsim_core"], cwd=ROOT
        )
        with tarfile.open(fileobj=io.BytesIO(packed)) as archive:
            archive.extractall(source, filter="data")
    run.ROOT = source
    return run.build(
        dest,
        HERE / "mixed_gradient_worker.rs",
        ("num_complex", "nalgebra"),
        rustc_args=["--cfg", "current"],
    )


def compare(binding, baseline, serial):
    # Count f64 payload differences, including signed zero, for every derivative.
    gradient_deltas = [
        abs(a - b) for a, b in zip(binding[1:], baseline[1:], strict=True)
    ]
    worst = max(range(len(gradient_deltas)), key=gradient_deltas.__getitem__)
    changed = sum(
        struct.pack(">d", a) != struct.pack(">d", b)
        for a, b in zip(binding[1:], baseline[1:], strict=True)
    )
    energy_error = abs(binding[0] - baseline[0])
    assert max(energy_error, gradient_deltas[worst]) < 1e-9
    return dict(
        vector_sha256_be_f64=sha256(
            struct.pack(f">{len(binding)}d", *binding)
        ).hexdigest(),
        energy_abs_delta=energy_error,
        energy_bits_match_baseline=bit_identical(binding[:1], baseline[:1]),
        gradient_components=len(gradient_deltas),
        gradient_components_with_changed_bits=changed,
        max_gradient_abs_delta=gradient_deltas[worst],
        worst_gradient_slot=worst,
        all_bits_match_candidate_serial=bit_identical(binding, serial),
    )


def measure(work, output, workers):
    trials, checks = [], []
    output.mkdir(parents=True, exist_ok=True)
    for depth in (8, 6):
        case = work / f"d{depth}"
        case.mkdir(exist_ok=True)
        f = fixture(128, depth, False)
        gates, angles = case / "gates", case / "angles"
        write_fixture(f, gates)
        points_file(angles, f.points)
        values, methods = {}, {}
        for version, threads in CONFIGS:
            os.environ["RAYON_NUM_THREADS"] = str(threads)
            methods[version, threads] = route(workers[version], gates, angles, 1)
        for trial in range(3):
            # Rotate the start and reverse the middle pass across fresh processes.
            order = CONFIGS[trial:] + CONFIGS[:trial]
            if trial == 1:
                order.reverse()
            for position, config in enumerate(order, 1):
                version, threads = config
                os.environ["RAYON_NUM_THREADS"] = str(threads)
                elapsed, rss, rows = bench.measure(
                    [workers[version], "reused", gates, angles]
                )
                assert len(rows) == len(f.points) and all(
                    len(row) == len(p) + 1 and all(map(math.isfinite, row))
                    for row, p in zip(rows, f.points, strict=True)
                )
                previous = values.setdefault(config, rows)
                assert all(
                    bit_identical(a, b) for a, b in zip(rows, previous, strict=True)
                )
                if trial == 0:
                    points_file(case / f"{version}-{threads}.rows", rows)
                trials.append(
                    dict(
                        circuit=f.name,
                        rounds=depth,
                        gates=len(f.gates),
                        terms=len(f.terms),
                        version=version,
                        rayon_threads=threads,
                        route=methods[config],
                        trial=trial + 1,
                        position=position,
                        bindings=len(rows),
                        elapsed_ns=elapsed,
                        ms_per_vector=elapsed / len(rows) / 1e6,
                        peak_rss_mib=rss,
                    )
                )
            print(f"{f.name} trial {trial + 1}/3", flush=True)
        for config, rows in values.items():
            version, threads = config
            for i, row in enumerate(rows):
                checked = compare(
                    row, values["baseline", 1][i], values["candidate", 1][i]
                )
                if version == "candidate":
                    assert checked["all_bits_match_candidate_serial"], (
                        f.name,
                        threads,
                        i,
                    )
                checks.append(
                    dict(
                        circuit=f.name,
                        rounds=depth,
                        version=version,
                        rayon_threads=threads,
                        route=methods[config],
                        binding=i,
                        **checked,
                    )
                )
        save(output / "deep-chain-trials.csv", trials)
        save(output / "deep-chain-checks.csv", checks)
    return checks


def record_spatial_errors(work, output, checks, reference_path):
    def read_rows(path):
        return [
            list(map(float, line.split())) for line in path.read_text().splitlines()
        ]

    reference = read_rows(reference_path)
    assert len(reference) == 2
    for check in checks:
        check["spatial_energy_abs_delta"] = None
        check["spatial_max_gradient_abs_delta"] = None
        if check["rounds"] != 8:
            continue
        version, threads, binding = (
            check["version"],
            check["rayon_threads"],
            check["binding"],
        )
        observed = read_rows(work / "d8" / f"{version}-{threads}.rows")[binding]
        energy, gradient = bench.max_errors([observed], [reference[binding]])
        assert max(energy, gradient) < 5e-12
        check["spatial_energy_abs_delta"] = energy
        check["spatial_max_gradient_abs_delta"] = gradient
    save(output / "deep-chain-checks.csv", checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--reference",
        action="store_true",
        help="check both target vectors against the independent spatial contraction",
    )
    args = parser.parse_args()
    os.environ.update(run.limits(1))
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        workers = {name: build_worker(work, name) for name in ("baseline", "candidate")}
        checks = measure(work, args.output, workers)
        if args.reference:
            subprocess.run(
                [
                    sys.executable,
                    HERE / "deep_chain_reference.py",
                    work / "oracle.rows",
                    "--observed",
                    work / "d8/candidate-1.rows",
                    "--checks",
                    args.output / "deep-chain-reference.csv",
                ],
                check=True,
            )
            record_spatial_errors(work, args.output, checks, work / "oracle.rows")
