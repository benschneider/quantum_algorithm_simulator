"""Check the unsplit public plan's energy and every Ry derivative at each binding."""

import argparse
import os
from pathlib import Path
import subprocess
import tempfile

import mpmath as mp

import bench
import run
from mixed_circuits import fixtures, write_fixture
from mixed_gradient_bench import reference_vectors
from wide_gradient_sweep import fixture, points_file
from zero_angle_cuts import save


def cases():
    yield fixture(512, 4, False)
    for ladder in (False, True):
        for depth in (3, 4):
            yield fixture(128, depth, ladder)
    yield from fixtures()


def check(f, rows, references, routes):
    records = []
    for i, (row, expected, route) in enumerate(
        zip(rows, references, routes, strict=True)
    ):
        assert len(row) == len(f.points[i]) + 1
        errors = [abs(mp.mpf(x) - y) for x, y in zip(row, expected, strict=True)]
        assert all(mp.isfinite(e) for e in errors)
        e, g = errors[0], max(errors[1:])
        assert max(e, g) < mp.mpf("5e-12"), (f.name, i, e, g)
        records.append(
            dict(
                circuit=f.name,
                binding=i,
                route=route,
                terms=len(f.terms),
                gradients=len(row) - 1,
                energy_error=mp.nstr(e, 12),
                max_gradient_error=mp.nstr(g, 12),
                worst_slot=errors[1:].index(g),
            )
        )
    assert len(records) == len(f.points)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("worker", type=Path, help="current mixed_gradient_worker binary")
    parser.add_argument("output", type=Path, help="accuracy CSV path")
    args = parser.parse_args()
    os.environ.update(run.limits(1))
    mp.mp.dps = 75
    worker = args.worker.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        gates, points = Path(tmp) / "gates", Path(tmp) / "angles"
        records = []
        for f in cases():
            write_fixture(f, gates)
            points_file(points, f.points)
            routes = subprocess.check_output(
                [worker, "method", gates, points], text=True
            ).splitlines()
            _, _, rows = bench.measure([worker, "reused", gates, points])
            records.extend(check(f, rows, reference_vectors(f), routes))
        save(args.output, records)


if __name__ == "__main__":
    main()
