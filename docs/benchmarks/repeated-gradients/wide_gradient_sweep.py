"""Measure the automatic reverse plan as observable support grows in depth and width."""

import argparse
import math
import os
from pathlib import Path
import random
import subprocess
import tempfile

import bench
import run
from mixed_circuits import mixed, write_fixture
from mixed_gradient_bench import build
from mixed_gradient_reference import reference
from zero_angle_cuts import save


def fixture(n, depth, ladder):
    f = mixed(n, depth, 443)
    if not ladder:
        return f
    # Keep all single-qubit gates, terms and bindings. Rotate through three
    # physical matchings: rungs, even leg bonds and odd leg bonds.
    rounds = []
    start = 0
    rng = random.Random(713)
    for layer in range(depth):
        rounds.extend(f.gates[start : start + 2 * n])
        start += 2 * n + (n - layer % 2) // 2
        if layer % 3 == 0:
            edges = f.layout
        else:
            edges = [
                (f.layout[j][leg], f.layout[j + 1][leg])
                for j in range(layer % 3 - 1, len(f.layout) - 1, 2)
                for leg in (0, 1)
            ]
        for a, b in edges:
            if rng.getrandbits(1):
                a, b = b, a
            rounds.append((rng.choice(("cx", "cz")), a, b))
    assert start == len(f.gates)
    f.gates = rounds
    f.name = f.name.replace("brickwork", "ladder")
    return f


CASES = [
    (2048, 2, "chain"),
    (512, 4, "chain"),
    (128, 3, "chain"),
    (128, 4, "chain"),
    (128, 4, "chain-one-pair"),
    (128, 6, "chain"),
    (128, 8, "chain"),
    (128, 3, "ladder"),
    (128, 4, "ladder"),
    (128, 6, "ladder"),
    (10, 6, "ladder"),
]


def points_file(path, points):
    path.write_text("".join(" ".join(map(repr, row)) + "\n" for row in points))


def sweep(folder, output, workers):
    trials, checks = [], []
    gates, points = folder / "gates", folder / "angles"
    for n, depth, family in CASES:
        f = fixture(n, depth, family == "ladder")
        if family == "chain-one-pair":
            # Pick the central physical rung, independently of its measured cost.
            f.terms = [f.terms[3 * (n // 4) + 1]]
            f.name += "-one-pair"
        write_fixture(f, gates)
        points_file(points, f.points)
        routes = subprocess.check_output(
            [workers["current"], "method", gates, points], text=True
        ).splitlines()
        assert len(routes) == 2 and routes[0] == routes[1]
        outputs = {}
        for trial in range(3):
            order = list(workers) if trial % 2 == 0 else list(reversed(workers))
            for version in order:
                ns, rss, rows = bench.measure(
                    [workers[version], "reused", gates, points]
                )
                assert all(len(row) == 1 + n * depth for row in rows) and len(rows) == 2
                assert outputs.setdefault(version, rows) == rows
                trials.append(
                    dict(
                        circuit=f.name,
                        route=routes[0],
                        version=version,
                        gates=len(f.gates),
                        trial=trial + 1,
                        ms_per_vector=ns / 2e6,
                        peak_rss_mib=rss,
                    )
                )
        old, new = outputs["previous"], outputs["current"]
        energy_delta, grad_delta = bench.max_errors(new, old)
        assert max(energy_delta, grad_delta) < 1e-8
        if routes[0] == "canonical-mps":
            assert old == new
        # Choose slots using only the seed, independently of gradient magnitudes.
        slots = random.Random(997).sample(range(n * depth), 4)
        shifted = []
        for i in slots:
            for sign in (1, -1):
                row = list(f.points[0])
                row[i] += sign * math.pi / 2
                shifted.append(row)
        points_file(points, shifted)
        _, _, values = bench.measure([workers["current"], "reused", gates, points])
        shift_error = max(
            abs((plus[0] - minus[0]) / 2 - new[0][1 + i])
            for i, plus, minus in zip(slots, values[::2], values[1::2], strict=True)
        )
        assert shift_error < 1e-9
        full_e = full_g = None
        if n <= 10:
            oracle = [
                reference(n, f.gates, f.terms, p, f.constant, full=True)
                for p in f.points
            ]
            full_e, full_g = map(float, bench.max_errors(new, oracle))
            assert max(full_e, full_g) < 1e-12
        checks.append(
            dict(
                circuit=f.name,
                route=routes[0],
                vectors=2,
                gradient_components=2 * n * depth,
                energy_delta=energy_delta,
                max_gradient_delta=grad_delta,
                bit_identical=old == new,
                shift_slots=" ".join(map(str, slots)),
                max_shift_error=shift_error,
                full_energy_error=full_e,
                full_gradient_error=full_g,
            )
        )
        print(f.name, routes[0], flush=True)
    output.mkdir(parents=True, exist_ok=True)
    save(output / "wide-gradient-trials.csv", trials)
    save(output / "wide-gradient-checks.csv", checks)


def partition_check(folder, output, worker):
    """Time the same full Hamiltonian with several resident public plans."""
    records = []
    gates, points = folder / "gates", folder / "angles"
    for n, ladder, batches in [(128, False, 4), (512, False, 4), (128, True, 2)]:
        f = fixture(n, 4, ladder)
        write_fixture(f, gates)
        points_file(points, f.points)
        whole = None
        for trial in range(3):
            for count in (1, batches) if trial % 2 == 0 else (batches, 1):
                suffix = [str(count)] if count > 1 else []
                cmd = [gates, points, *suffix]
                routes = subprocess.check_output(
                    [worker, "method", *cmd], text=True
                ).splitlines()
                assert len(set(routes)) == 1
                ns, rss, rows = bench.measure([worker, "reused", *cmd])
                if whole is None:
                    assert count == 1
                    whole = rows
                e, g = bench.max_errors(rows, whole)
                assert max(e, g) < 1e-9
                records.append(
                    dict(
                        circuit=f.name,
                        batches=count,
                        route=routes[0],
                        trial=trial + 1,
                        ms_per_vector=ns / 2e6,
                        peak_rss_mib=rss,
                        energy_delta=e,
                        max_gradient_delta=g,
                    )
                )
    save(output / "wide-gradient-partitions.csv", records)


def wide_reference(folder, output, worker):
    f = fixture(2048, 2, False)
    gates, points = folder / "gates", folder / "angles"
    write_fixture(f, gates)
    points_file(points, f.points[:1])
    _, _, rows = bench.measure([worker, "first", gates, points])
    oracle = reference(f.n, f.gates, f.terms, f.points[0], f.constant)
    e, g = bench.max_errors(rows, [oracle])
    assert max(e, g) < 1e-12
    save(
        output / "wide-gradient-reference.csv",
        [
            dict(
                circuit=f.name,
                binding=0,
                terms=len(f.terms),
                gradients=len(oracle) - 1,
                energy_error=float(e),
                max_gradient_error=float(g),
            )
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    os.environ.update(run.limits(1))
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        binaries = {k: build(work, k == "current") for k in ("previous", "current")}
        sweep(work, args.output, binaries)
        partition_check(work, args.output, binaries["current"])
        wide_reference(work, args.output, binaries["current"])
