"""Compare complete gradients from the production reverse plan and bounded dense windows."""

import argparse
import os
from pathlib import Path
import random
import tempfile

import mpmath as mp

import bench
import run
from active_wire_bench import cases
from active_wire_reference import check_eight_wire_cases, reference
from one_rotation import write_points
from zero_angle_cuts import HERE, TRIALS, save


def dense_input(n):
    rng = random.Random(20261204)
    return [(layer, q, rng.uniform(-2, 2)) for layer in range(3) for q in range(n)]


def verify(row, ref):
    assert len(row) == len(ref)
    errors = [abs(mp.mpf(value) - target) for value, target in zip(row, ref, strict=True)]
    assert all(mp.isfinite(e) for e in errors)
    return errors[0], max(errors[1:])


def compare(folder, output):
    builds = {}
    for name, source, dependencies in [
        ("production", "mps.rs", ("num_complex", "nalgebra")),
        ("window", "observable_windows.rs", ("num_complex",)),
    ]:
        location = folder / name
        location.mkdir()
        builds[name] = run.build(location, HERE / source, dependencies)
    workers = [
        ("production", builds["production"], ""),
        ("one-center", builds["window"], "1"),
        ("two-centers", builds["window"], "2"),
    ]
    small = dense_input(8)
    check_eight_wire_cases([small])
    path = folder / "angles.txt"
    write_points(path, 8, [small])
    ref = reference(8, small)
    for _, exe, group in workers:
        _, _, (row,) = bench.measure([exe, "mps-reverse", "8", path, group])
        e, g = verify(row, ref)
        assert max(e, g) < mp.mpf("2e-14")

    n = 512
    points = cases(n)
    points["all-active"] = dense_input(n)
    records = []
    for point in ["3r-1w-adjacent", "12r-12w-adjacent", "12r-12w-spread", "all-active"]:
        active = points[point]
        ref = reference(n, active)
        write_points(path, n, [active])
        for mode in ["mps-reverse", "mps-first"]:
            for trial in range(TRIALS):
                offset = trial % len(workers)
                for name, exe, group in workers[offset:] + workers[:offset]:
                    ns, rss, (row,) = bench.measure([exe, mode, str(n), path, group])
                    energy_error, grad_error = verify(row, ref)
                    if name == "production":
                        assert max(energy_error, grad_error) < mp.mpf("2e-13")
                    else:
                        assert energy_error < mp.mpf("4e-14")
                        assert grad_error < mp.mpf("4e-15")
                    records.append(
                        dict(
                            point=point,
                            qubits=n,
                            nonzero_rotations=len(active),
                            active_wires=len({q for _, q, _ in active}),
                            components=len(row) - 1,
                            mode=mode,
                            trial=trial + 1,
                            method=name,
                            ms=ns / 1e6,
                            peak_rss_mib=rss,
                            energy_error=mp.nstr(energy_error, 10),
                            max_gradient_error=mp.nstr(grad_error, 10),
                        )
                    )
    output.mkdir(exist_ok=True, parents=True)
    save(output / "observable-window-trials.csv", records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    os.environ.update(run.limits(1))
    mp.mp.dps = 60
    with tempfile.TemporaryDirectory() as temp:
        compare(Path(temp), args.output)


if __name__ == "__main__":
    main()
