"""Compare automatic general light cones with the previous public MPS reverse plan."""

import argparse
import io
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile

import mpmath as mp

import bench
import run
from active_wire_reference import reference as ising_reference
from mixed_circuits import fixtures, mixed, write_fixture
from mixed_gradient_reference import check_small, reference
from zero_angle_cuts import HERE, ROOT, save

BASELINE = "576f334"


def build(folder, current):
    root = ROOT if current else folder / "baseline"
    if not current:
        root.mkdir(exist_ok=True)
        files = subprocess.check_output(
            ["git", "archive", BASELINE, "crates/quantsim_core"], cwd=ROOT
        )
        with tarfile.open(fileobj=io.BytesIO(files)) as archive:
            archive.extractall(root, filter="data")
    run.ROOT = root
    dest = folder / ("current" if current else "previous")
    dest.mkdir(exist_ok=True)
    return run.build(
        dest,
        HERE / "mixed_gradient_worker.rs",
        ("num_complex", "nalgebra"),
        rustc_args=["--cfg", "current"] if current else [],
    )


def reference_vectors(f):
    if f.name.startswith("ising"):
        return [
            ising_reference(
                f.n, [(i // f.n, i % f.n, a) for i, a in enumerate(row) if a]
            )
            for row in f.points
        ]
    return [
        reference(f.n, f.gates, f.terms, row, f.constant, full=f.n <= 12)
        for row in f.points
    ]


def small_checks():
    for depth, seed, shuffled in [
        (2, 83, False),
        (2, 197, False),
        (2, 311, True),
        (10, 71, False),
        (3, 107, True),
    ]:
        f = mixed(8, depth, seed, shuffled)
        for row in f.points:
            check_small(8, f.gates, f.terms, row, f.constant)


def measure(folder, output, workers, refs, trials):
    timings, accuracy = [], []
    gate_path, params = folder / "gates.txt", folder / "params.txt"
    for f in fixtures():
        write_fixture(f, gate_path)
        params.write_text("".join(" ".join(map(repr, p)) + "\n" for p in f.points))
        routes = subprocess.check_output(
            [workers["current"], "method", gate_path, params], text=True
        ).splitlines()
        assert len(routes) == len(f.points)
        rows_by_method = {}
        cases = [("reused", f.points), ("first", f.points[:1])]
        for mode, points in cases:
            params.write_text("".join(" ".join(map(repr, p)) + "\n" for p in points))
            methods = list(workers)
            for trial in range(trials):
                for method in methods:
                    ns, rss, rows = bench.measure(
                        [workers[method], mode, gate_path, params]
                    )
                    for p, row in enumerate(rows):
                        assert len(row) == 1 + len(points[p])
                        assert rows_by_method.setdefault((method, p), row) == row
                    timings.append(
                        dict(
                            circuit=f.name,
                            qubits=f.n,
                            gates=len(f.gates),
                            parameters=len(points[0]),
                            mode=mode,
                            method=method,
                            trial=trial + 1,
                            points=len(points),
                            ms_per_call=ns / len(points) / 1e6,
                            peak_rss_mib=rss,
                        )
                    )
                methods.reverse()
        for (method, p), row in rows_by_method.items():
            errors = [
                abs(mp.mpf(x) - y) for x, y in zip(row, refs[f.name][p], strict=True)
            ]
            assert all(mp.isfinite(e) for e in errors)
            assert max(errors) < mp.mpf("5e-12"), (f.name, method, p, max(errors))
            grad = errors[1:]
            if method == "current":
                if routes[p] == "observable-cones":
                    assert errors[0] < mp.mpf("3e-14") and max(grad) < mp.mpf(
                        "4e-15"
                    ), (f.name, p, errors[0], max(grad))
                else:
                    assert row == rows_by_method["previous", p], (f.name, p, routes[p])
            accuracy.append(
                dict(
                    circuit=f.name,
                    qubits=f.n,
                    gates=len(f.gates),
                    parameters=len(grad),
                    method=method,
                    point=p,
                    route=routes[p] if method == "current" else "previous-auto",
                    energy_error=mp.nstr(errors[0], 10),
                    max_gradient_error=mp.nstr(max(grad), 10),
                    rms_gradient_error=mp.nstr(
                        mp.sqrt(mp.fsum(e * e for e in grad) / len(grad)), 10
                    ),
                    worst_slot=grad.index(max(grad)),
                    equals_previous=row == rows_by_method["previous", p],
                )
            )
    output.mkdir(parents=True, exist_ok=True)
    save(output / "mixed-cone-trials.csv", timings)
    save(output / "mixed-cone-accuracy.csv", accuracy)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--trials", type=int, default=5)
    args = parser.parse_args()
    assert args.trials > 0
    mp.mp.dps = 60
    os.environ.update(run.limits(1))
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        workers = {m: build(folder, m == "current") for m in ["previous", "current"]}
        small_checks()
        refs = {f.name: reference_vectors(f) for f in fixtures()}
        measure(folder, args.output, workers, refs, args.trials)


if __name__ == "__main__":
    main()
