"""Sweep the number of nonzero rotations separately from the number of distinct active wires."""

import argparse
import math
import os
from pathlib import Path
import random
import subprocess
import tempfile

import mpmath as mp

import bench
import run
from one_rotation import build, write_points
from zero_angle_cuts import TRIALS, save


SHAPES = (
    (0, 0),
    (1, 1),
    (2, 2),
    (3, 1),
    (3, 2),
    (3, 3),
    (6, 2),
    (6, 3),
    (6, 4),
    (6, 5),
    (6, 6),
    (12, 4),
    (12, 6),
    (7, 7),
    (8, 8),
    (9, 9),
    (10, 10),
    (16, 10),
    (17, 10),
    (27, 9),
    (11, 11),
    (12, 12),
)


def cases(n=512):
    points = {}
    for rotations, width in SHAPES:
        if width > n:
            continue
        for spread in (False, True):
            if rotations == 0 and spread:
                continue
            rng = random.Random(1013 * rotations + 643 * width + int(spread))
            if spread and width > 1:
                wires = [j * (n - 1) // (width - 1) for j in range(width)]
            else:
                start = 0 if spread else (n - width) // 2
                wires = list(range(start, start + width))
            rng.shuffle(wires)
            layers = [rng.sample(range(3), 3) for _ in wires]
            active = []
            for j in range(rotations):
                slot = j % width
                angle = rng.uniform(-2.0, 2.0)
                if spread and (rotations, width) == (12, 6) and j == rotations - 1:
                    angle = 1e-12
                active.append((layers[slot][j // width], wires[slot], angle))
            label = f"{rotations}r-{width}w-" + ("spread" if spread else "adjacent")
            points[label] = active
    return points


def measure(folder, output, references, trials=TRIALS):
    n = 512
    points = cases(n)
    traces = {}
    timings = []
    cold_cases = {"3r-1w-adjacent", "12r-4w-spread", "8r-8w-adjacent", "12r-12w-spread"}
    for name, active in points.items():
        count = len(active)
        width = len({q for _, q, _ in active})
        for cold in [False, True] if name in cold_cases else [False]:
            path = folder / "angles"
            write_points(path, n, [active])
            mode = "mps-first" if cold else "mps-reverse"
            methods = ["previous", "production"]
            for trial in range(trials):
                for method in methods:
                    ns, rss, (row,) = bench.measure(
                        [folder / method / "worker", mode, str(n), path, ""]
                    )
                    assert len(row) == 1 + 3 * n and all(map(math.isfinite, row))
                    assert traces.setdefault((method, name), row) == row
                    timings.append(
                        dict(
                            wires=n,
                            point=name,
                            rotations=count,
                            active_wires=width,
                            method=method,
                            first_call=cold,
                            trial=trial + 1,
                            us_per_call=ns / 1000,
                            peak_rss_mib=rss,
                        )
                    )
                methods.reverse()
    accuracy = []
    for (method, name), row in traces.items():
        ref = references[name]
        energy, *grad = [abs(mp.mpf(a) - b) for a, b in zip(row, ref, strict=True)]
        peak = max(grad)
        worst = grad.index(peak)
        active = points[name]
        distinct = len({wire for _, wire, _ in active})
        # This fixture uses 512 wires, so ten active wires fill the
        # spectator budget exactly. Test both sides of the rotation budget.
        over_active_budget = distinct > 10 or len(active) * (1 << distinct) > 16_384
        unchanged = row == traces["previous", name]
        if method == "production" and len(active) <= 2:
            assert unchanged, name
        # Beyond the active-wire budget, a local observable can still admit a
        # cone. A changed result must pass the stricter independent oracle.
        historical_fallback = over_active_budget and unchanged
        limit = mp.mpf(
            "1e-12" if historical_fallback or method == "previous" else "1e-14"
        )
        assert energy < mp.mpf("1e-12") and peak < limit, (name, method, energy, peak)
        accuracy.append(
            dict(
                wires=n,
                point=name,
                method=method,
                components=len(grad),
                energy=repr(row[0]),
                # Legacy CSV name: fallback from the active-wire method.
                expected_fallback=over_active_budget,
                nearest_binary64_energy=row[0] == float(ref[0]),
                abs_energy_error=mp.nstr(energy, 10),
                max_abs_gradient_error=mp.nstr(peak, 10),
                rms_gradient_error=mp.nstr(
                    mp.sqrt(mp.fsum(x * x for x in grad) / len(grad)), 10
                ),
                worst_layer=worst // n,
                worst_wire=worst % n,
                equals_previous=unchanged,
            )
        )
    # One plan also switches between the changing angle vectors in authored order.
    mixed = folder / "changed"
    write_points(mixed, n, points.values())
    for method in ["previous", "production"]:
        _, _, rows = bench.measure(
            [folder / method / "worker", "mps-reverse", str(n), mixed, ""]
        )
        assert rows == [traces[method, name] for name in points]
    output.mkdir(parents=True, exist_ok=True)
    save(output / "active-wire-trials.csv", timings)
    save(output / "active-wire-accuracy.csv", accuracy)


def pilot(folder, output):
    from active_wire_reference import reference

    previous = build(folder, "previous", "923dabf")
    run.ROOT = folder / "baseline"
    subprocess.run(
        ["git", "apply", "--unidiff-zero", bench.HERE / "active-wire-pilot.patch"],
        cwd=run.ROOT,
        check=True,
    )
    pilot_dir = folder / "pilot"
    pilot_dir.mkdir()
    active = run.build(pilot_dir, bench.HERE / "mps.rs", ("num_complex", "nalgebra"))
    methods = [("active", active), ("previous", previous)]
    timings = []
    path = folder / "angles"
    for width in range(6, 11):
        for layers in (1, 2, 3):
            points = [
                [
                    (k, 242 + j, 0.3 + 0.02 * j + 0.08 * k + 0.007 * p)
                    for j in range(width)
                    for k in range(layers)
                ]
                for p in range(2)
            ]
            write_points(path, 512, points)
            refs = [reference(512, point) for point in points]
            for trial in range(3):
                for method, worker in methods if trial % 2 == 0 else methods[::-1]:
                    ns, rss, rows = bench.measure(
                        [worker, "mps-reverse", "512", path, ""]
                    )
                    for row, ref in zip(rows, refs, strict=True):
                        assert max(
                            abs(mp.mpf(a) - b) for a, b in zip(row, ref, strict=True)
                        ) < mp.mpf("1e-12")
                    timings.append(
                        dict(
                            wires=512,
                            active=width,
                            nonzero=layers * width,
                            method=method,
                            trial=trial + 1,
                            ms=ns / 2e6,
                            rss_mib=rss,
                        )
                    )
    output.mkdir(parents=True, exist_ok=True)
    save(output / "active-wire-pilot.csv", timings)


def main():
    from active_wire_reference import check_eight_wire_cases, reference

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--pilot",
        action="store_true",
        help="replay the three-trial crossover calibration with the pre-selector engine",
    )
    args = parser.parse_args()
    mp.mp.dps = 60
    os.environ.update(run.limits(1))
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        if args.pilot:
            pilot(folder, args.output)
            return
        for method in ("previous", "production"):
            build(folder, method, "923dabf")
        check_eight_wire_cases(cases(8).values())
        oracle = {name: reference(512, active) for name, active in cases().items()}
        measure(folder, args.output, oracle)


if __name__ == "__main__":
    main()
