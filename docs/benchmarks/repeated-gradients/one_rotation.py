"""Benchmark one or two changing Ry angles and check every derivative by sparse parameter shift."""

import argparse
from functools import lru_cache
import io
import math
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

import mpmath as mp

import bench
import run
from zero_angle_cuts import HERE, ROOT, TRIALS, save


def points(n):
    # One entry per (layer, wire, angle). The inactive variables retain
    # their own derivative slots in every returned gradient vector.
    return {
        "zero": (),
        "first-left": ((0, 0, 0.7),),
        "middle-center": ((1, n // 2, -1.2),),
        "last-right": ((2, n - 1, 2.1),),
        "small-interior": ((1, n // 2 - 1, 1e-12),),
    }


def two_rotation_points(n):
    q = n // 2
    return {
        "zero": (),
        "one": ((1, q, -1.2),),
        "same-center": ((0, q, 0.7), (2, q, -1.2)),
        "same-left": ((1, 0, -0.9), (2, 0, 0.43)),
        "neighbors-across-sites": ((0, q - 1, 0.81), (2, q, -1.2)),
        "neighbors-same-site": ((2, q, 0.4), (2, q + 1, 1.19)),
        "opposite-ends": ((2, n - 1, 2.1), (0, 0, -0.75)),
        "separated-tiny": ((1, q - 1, 1e-12), (0, 1, 1.3)),
    }


def write_points(path, n, cases):
    with path.open("w") as out:
        for active in cases:
            row = [0.0] * (3 * n)
            for layer, q, angle in active:
                row[layer * n + q] = angle
            out.write(" ".join(map(repr, row)) + "\n")


@lru_cache(maxsize=None)
def half_angle(theta):
    return mp.sin(theta / 2), mp.cos(theta / 2)


@lru_cache(maxsize=None)
def phase(layer, q):
    # Promote the circuit's binary64 phase angle before 60-digit trigonometry.
    return mp.exp(mp.j * mp.mpf(0.27 + 0.07 * q + 0.11 * layer))


def sparse_energy(n, rotations):
    state = {0: mp.mpc(1)}
    for layer in range(3):
        for (k, q), theta in rotations.items():
            if k != layer or not theta:
                continue
            s, c = half_angle(theta)
            bit = 1 << q
            after = {}
            for b, z in state.items():
                after[b] = after.get(b, 0) + c * z
                after[b ^ bit] = after.get(b ^ bit, 0) + (-s if b & bit else s) * z
            state = after
        for b in state:
            # Each occupied bit gains its local phase. Each occupied edge contributes a CZ sign.
            bits = b
            while bits:
                lsb = bits & -bits
                state[b] *= phase(layer, lsb.bit_length() - 1)
                bits ^= lsb
            if (b & (b >> 1)).bit_count() % 2:
                state[b] = -state[b]
    assert len(state) <= 1 << len({wire for _, wire in rotations})
    energy = mp.mpf(0)
    for b, z in state.items():
        domain_walls = ((b ^ (b >> 1)) & ((1 << (n - 1)) - 1)).bit_count()
        energy += abs(z) ** 2 * (2 * domain_walls - (n - 1))
        for c, v in state.items():
            if (c ^ b).bit_count() == 1:
                energy += mp.mpf(-0.7) * (z.conjugate() * v).real
    return energy


def reference(n, active):
    rotations = {(k, q): mp.mpf(v) for k, q, v in active}
    result = [sparse_energy(n, rotations)]
    for k in range(3):
        for q in range(n):
            original = rotations.get((k, q), 0)
            shifted = dict(rotations)
            shifted[k, q] = original + mp.pi / 2
            plus = sparse_energy(n, shifted)
            shifted[k, q] = original - mp.pi / 2
            result.append((plus - sparse_energy(n, shifted)) / 2)
    return result


def check_oracle(folder, cases=points):
    n = 8
    path = folder / "controls"
    active = list(cases(n).values())
    three_angles = ((0, 2, -0.6), (1, 3, 0.2), (2, 5, 1e-12))
    write_points(path, n, [*active, three_angles])
    output = subprocess.check_output(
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
    dense = [list(map(mp.mpf, line.split())) for line in output.splitlines()]
    for case, target in zip(active, dense[:-1], strict=True):
        row = reference(n, case)
        assert max(abs(a - b) for a, b in zip(row, target, strict=True)) < mp.mpf(
            "1e-55"
        )
    for method in ("previous", "production"):
        _, _, rows = bench.measure(
            [folder / method / "worker", "mps-reverse", str(n), path, ""]
        )
        errors = [
            abs(mp.mpf(a) - b)
            for row, ref in zip(rows, dense, strict=True)
            for a, b in zip(row, ref, strict=True)
        ]
        assert max(errors) < mp.mpf("4e-14"), (method, max(errors))
        if method == "previous":
            fallback = rows[-1]
        else:
            assert rows[-1] == fallback, "three-active-rotation control changed"


def build(folder, method, revision="b075f13"):
    destination = folder / method
    destination.mkdir(exist_ok=True)
    run.ROOT = ROOT
    if method == "previous":
        run.ROOT = folder / "baseline"
        data = subprocess.check_output(
            ["git", "archive", revision, "crates/quantsim_core"], cwd=ROOT
        )
        with tarfile.open(fileobj=io.BytesIO(data)) as archive:
            archive.extractall(run.ROOT, filter="data")
    return run.build(destination, HERE / "mps.rs", ("num_complex", "nalgebra"))


def run_bench(folder, output, oracle, two=False):
    n = 512
    cases = two_rotation_points(n) if two else points(n)
    traces = {}
    trials = []
    groups = []
    if two:
        for label, names in [
            ("same-wire", ["same-center", "same-left"]),
            ("neighbors", ["neighbors-across-sites", "neighbors-same-site"]),
            ("separated", ["opposite-ends", "separated-tiny"]),
            ("one", ["one", "one"]),
            ("zero", ["zero", "zero"]),
        ]:
            groups.append((label, "mps-reverse", names))
            groups.append((label + "-first", "mps-first", names[:1]))
    else:
        mixed = list(cases)[1:]
        groups = [
            ("changed", "mps-reverse", mixed),
            ("changed-first", "mps-first", ["middle-center"]),
            ("zero", "mps-reverse", ["zero"] * len(mixed)),
            ("zero-first", "mps-first", ["zero"]),
        ]
    for label, mode, names in groups:
        path = folder / "angles"
        write_points(path, n, [cases[key] for key in names])
        methods = ["previous", "production"]
        for trial in range(TRIALS):
            for method in methods:
                ns, rss, rows = bench.measure(
                    [folder / method / "worker", mode, str(n), path, ""]
                )
                for name, row in zip(names, rows, strict=True):
                    assert len(row) == 1 + 3 * n and all(map(math.isfinite, row))
                    assert row == traces.setdefault((method, name), row)
                trials.append(
                    dict(
                        wires=n,
                        evaluation=label,
                        method=method,
                        trial=trial + 1,
                        points=len(names),
                        us_per_call=ns / (1000 * len(names)),
                        peak_rss_mib=rss,
                    )
                )
            methods.reverse()
    accuracy = []
    for (method, name), row in traces.items():
        reference_row = oracle[name]
        energy, *g = [
            abs(mp.mpf(v) - r) for v, r in zip(row, reference_row, strict=True)
        ]
        peak = max(g)
        pos = g.index(peak)
        rms = mp.sqrt(mp.fsum(v * v for v in g) / len(g))
        nearest_energy = row[0] == float(reference_row[0])
        if method == "production":
            assert nearest_energy, (name, row[0], reference_row[0])
        previous_limit = mp.mpf("2e-13" if two else "5e-14")
        production_limit = mp.mpf("2e-15" if two else "1e-15")
        gradient_limit = production_limit if method == "production" else previous_limit
        assert energy < previous_limit and peak < gradient_limit, (
            name,
            method,
            energy,
            peak,
        )
        accuracy.append(
            dict(
                wires=n,
                point=name,
                method=method,
                components=len(g),
                energy=repr(row[0]),
                nearest_binary64_energy=nearest_energy,
                abs_energy_error=mp.nstr(energy, 10),
                max_abs_gradient_error=mp.nstr(peak, 10),
                rms_gradient_error=mp.nstr(rms, 10),
                worst_layer=pos // n,
                worst_wire=pos % n,
            )
        )
    assert traces[("previous", "zero")] == traces[("production", "zero")]
    if two:
        assert traces[("previous", "one")] == traces[("production", "one")]
    output.mkdir(parents=True, exist_ok=True)
    prefix = "two-rotation" if two else "one-rotation"
    save(output / f"{prefix}-trials.csv", trials)
    save(output / f"{prefix}-accuracy.csv", accuracy)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--two",
        action="store_true",
        help="compare two active rotations with the archived 8c28796 engine",
    )
    args = parser.parse_args()
    os.environ.update(run.limits(1))
    mp.mp.dps = 60
    cases = two_rotation_points if args.two else points
    revision = "8c28796" if args.two else "b075f13"
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for method in ("previous", "production"):
            build(folder, method, revision)
        check_oracle(folder, cases)
        oracle = {name: reference(512, active) for name, active in cases(512).items()}
        run_bench(folder, args.output, oracle, args.two)


if __name__ == "__main__":
    main()
