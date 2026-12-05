"""Replay the wide-gradient fixtures on the pinned and tuned public reverse plans."""

import argparse
import io
import math
import os
from pathlib import Path
import statistics
import struct
import subprocess
import sys
import tarfile
import tempfile

import bench
import run
from mixed_circuits import write_fixture
from wide_gradient_sweep import CASES, fixture, points_file
from zero_angle_cuts import HERE, ROOT, save

BASELINE = "088a65e890768dec44d76979e5a8734ab8a7ab34"
TARGET = (512, 4, "chain")
DEEP_CONTROL = (128, 6, "chain")


def build_workers(work):
    pinned = work / "pinned"
    source = subprocess.check_output(
        ["git", "archive", BASELINE, "crates/quantsim_core"], cwd=ROOT
    )
    with tarfile.open(fileobj=io.BytesIO(source)) as archive:
        archive.extractall(pinned, filter="data")
    binaries = {}
    for name, root in [("baseline", pinned), ("tuned", ROOT)]:
        run.ROOT = root
        dest = work / name
        dest.mkdir()
        binaries[name] = run.build(
            dest,
            HERE / "mixed_gradient_worker.rs",
            ("num_complex", "nalgebra"),
            rustc_args=["--cfg", "current"],
        )
    return binaries


def bit_identical(row, other):
    fmt = f">{len(row)}d"
    return struct.pack(fmt, *row) == struct.pack(fmt, *other)


def route(worker, gates, angles, plans):
    extra = [str(plans)] if plans > 1 else []
    methods = subprocess.check_output(
        [worker, "method", gates, angles, *extra], text=True
    ).splitlines()
    assert len(methods) == (plans if plans > 1 else 2) and len(set(methods)) == 1
    return methods[0]


def measure(work, output, workers):
    trials, checks, summaries = [], [], []
    output.mkdir(parents=True, exist_ok=True)
    for case in CASES:
        n, depth, family = case
        f = fixture(n, depth, family == "ladder")
        if family == "chain-one-pair":
            f.terms = [f.terms[3 * (n // 4) + 1]]
            f.name += "-one-pair"
        gates, angles, first = (work / name for name in ("gates", "angles", "first"))
        write_fixture(f, gates)
        points_file(angles, f.points)
        points_file(first, f.points[:1])

        # Query both public selectors outside the timer, then compare their full results.
        os.environ["RAYON_NUM_THREADS"] = "1"
        routes = {
            (name, 1): route(worker, gates, angles, 1)
            for name, worker in workers.items()
        }
        configs = [("baseline", 1, 1, "reused"), ("tuned", 1, 1, "reused")]
        if routes["tuned", 1] == "observable-cones" or case == DEEP_CONTROL:
            configs.extend(("tuned", w, 1, "reused") for w in (2, 4, 8))
        if case == TARGET:
            configs += [("baseline", 1, 1, "first"), ("tuned", 1, 1, "first")]
            configs.extend(("tuned", w, 1, "first") for w in (2, 4, 8))
            # The partition worker reports one route per plan at the first binding.
            second = work / "second"
            points_file(second, f.points[1:])
            for name, worker in workers.items():
                routes[name, 4] = route(worker, gates, first, 4)
                assert route(worker, gates, second, 4) == routes[name, 4]
                configs.append((name, 1, 4, "reused"))

        results = {}
        for trial in range(1, 4):
            order = configs if trial % 2 else list(reversed(configs))
            for config in order:
                name, threads, count, mode = config
                os.environ["RAYON_NUM_THREADS"] = str(threads)
                extra = [str(count)] if count > 1 else []
                path = first if mode == "first" else angles
                ns, rss, rows = bench.measure(
                    [workers[name], mode, gates, path, *extra]
                )
                assert len(rows) == (1 if mode == "first" else 2)
                assert all(
                    len(r) == n * depth + 1 and all(map(math.isfinite, r)) for r in rows
                )
                previous = results.setdefault(config, rows)
                assert all(
                    bit_identical(a, b) for a, b in zip(rows, previous, strict=True)
                )
                trials.append(
                    dict(
                        circuit=f.name,
                        terms=len(f.terms),
                        mode=mode,
                        version=name,
                        rayon_threads=threads,
                        plans=count,
                        route=routes[name, count],
                        trial=trial,
                        bindings=len(rows),
                        elapsed_ns=ns,
                        ms_per_vector=ns / len(rows) / 1e6,
                        peak_rss_mib=rss,
                    )
                )

        baseline = results["baseline", 1, 1, "reused"]
        serial = results["tuned", 1, 1, "reused"]
        for config, rows in results.items():
            name, threads, count, mode = config
            group = [
                t
                for t in trials
                if t["circuit"] == f.name
                and (t["version"], t["rayon_threads"], t["plans"], t["mode"]) == config
            ]
            assert len(group) == 3
            summaries.append(
                dict(
                    circuit=f.name,
                    mode=mode,
                    version=name,
                    rayon_threads=threads,
                    plans=count,
                    route=routes[name, count],
                    median_ms_per_vector=statistics.median(
                        t["ms_per_vector"] for t in group
                    ),
                    max_peak_rss_mib=max(t["peak_rss_mib"] for t in group),
                )
            )
            for i, row in enumerate(rows):
                energy_error, grad_error = bench.max_errors([row], [baseline[i]])
                assert max(energy_error, grad_error) < 1e-9
                same_baseline = bit_identical(row, baseline[i])
                same_serial = bit_identical(row, serial[i])
                if name == "tuned" and count == 1:
                    assert same_serial, (f.name, config, i)
                    if routes["tuned", 1] == routes["baseline", 1] == "canonical-mps":
                        assert same_baseline, (f.name, config, i)
                checks.append(
                    dict(
                        circuit=f.name,
                        mode=mode,
                        version=name,
                        rayon_threads=threads,
                        plans=count,
                        binding=i,
                        gradient_components=len(row) - 1,
                        route=routes[name, count],
                        baseline_energy_delta=energy_error,
                        max_baseline_gradient_delta=grad_error,
                        baseline_bit_identical=same_baseline,
                        tuned_serial_bit_identical=same_serial,
                    )
                )
        print(f.name, routes["baseline", 1], "->", routes["tuned", 1], flush=True)
        for label, records in [
            ("trials", trials),
            ("checks", checks),
            ("summary", summaries),
        ]:
            save(output / f"tuned-gradient-{label}.csv", records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--reference",
        action="store_true",
        help="also check the tuned worker against the independent high-precision reference",
    )
    args = parser.parse_args()
    os.environ.update(run.limits(1))
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        workers = build_workers(folder)
        measure(folder, args.output, workers)
        if args.reference:
            subprocess.run(
                [
                    sys.executable,
                    HERE / "tuned_cone_reference.py",
                    workers["tuned"],
                    args.output / "tuned-cone-reference.csv",
                ],
                check=True,
            )
