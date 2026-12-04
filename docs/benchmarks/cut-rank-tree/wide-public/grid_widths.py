"""Sweep rectangular core widths under the public worker's 256 MiB guard."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import struct
import tempfile

import numpy as np

from bench import ZERO, add, multiply, normalized, run_one
from frontier_trials import wider

# Keep the 160-wire controls and the narrow/wide coefficient transitions paired.
SHAPES = [
    (6, 10, 160),
    (6, 21, 160),
    (6, 22, 160),
    (6, 40, 272),
    (6, 42, 300),
    (6, 43, 300),
    (6, 80, 512),
    (6, 85, 560),
    (6, 86, 560),
    (10, 10, 160),
    (10, 12, 160),
    (10, 13, 160),
    (11, 11, 160),
    (11, 12, 160),
    (12, 12, 160),
    (13, 13, 201),
    (14, 14, 228),
]


def unit(power):
    return tuple(
        (1 if power % 8 < 4 else -1) if i == power % 4 else 0 for i in range(4)
    )


def grid_coefficients(height, width, phase, address, complement):
    """Exact column transfer independent of the public graph planner and row order.

    A Walsh butterfly sums the horizontal-edge signs across each column cut.
    Cyclotomic coefficients are arbitrary-precision Python integers. External
    wires and the core clique sign depend only on the selected count modulo four.
    """
    count = height * width
    if height > 14:
        raise ValueError("reference scratch is capped at 16384 column assignments")
    states = np.arange(1 << height, dtype=np.intp)
    weight = np.array([int(x).bit_count() for x in states], dtype=np.intp)
    vertical = np.array([int(x & (x >> 1)).bit_count() for x in states], dtype=np.intp)
    local_phases = []
    for col in range(width):
        exponents = 4 * vertical
        for row in range(height):
            q = col * height + row
            exponents = exponents + ((states >> row) & 1) * (
                phase[q] + 4 * ((address >> q) & 1)
            )
        local_phases.append(exponents % 8)

    # Fourier expansion of the four external weights separates columns again.
    cloud = []
    for residue in range(4):
        total = unit(0)
        for q in range(count, len(phase)):
            power = phase[q] + 4 * ((address >> q & 1) ^ (residue & 1))
            total = multiply(total, add(unit(0), unit(power)))
        if complement and residue >= 2:
            total = tuple(-v for v in total)
        cloud.append(total)

    result = ZERO
    slots = np.arange(4)
    for mode in range(4):
        factor = ZERO
        for residue, term in enumerate(cloud):
            factor = add(factor, multiply(term, unit(-2 * mode * residue)))
        if not any(factor):
            continue
        table = np.zeros((len(states), 4), dtype=object)
        table[0, 0] = 1
        for col_phases in local_phases:
            for bit in range(height):
                step = 1 << bit
                block = table.reshape(-1, 2 * step, 4)
                left, right = block[:, :step], block[:, step:]
                diff = left - right
                left += right
                right[:] = diff
            exponent = (col_phases + 2 * mode * weight) % 8
            source = (slots - exponent[:, None]) % 4
            sign = 1 - 2 * (((source + exponent[:, None]) // 4) % 2)
            table = np.take_along_axis(table, source, axis=1) * sign
        result = add(result, multiply(tuple(table.sum(axis=0)), factor))
    assert all(x % 4 == 0 for x in result)
    return tuple(x // 4 for x in result)


def grid_reference(height, width, phase, address, complement):
    return normalized(
        grid_coefficients(height, width, phase, address, complement), 2 * len(phase)
    )


def sweep(before, after, output, repeats):
    rows, amplitudes, statuses = [], {}, {}
    workers = [("before", before), ("after", after)]
    with tempfile.TemporaryDirectory() as folder:
        files = [Path(folder) / x for x in ("gates", "queries", "result")]
        gates, queries, result = files
        for height, width, n in SHAPES:
            for complement in (False, True):
                kind = ("complement-" if complement else "") + f"grid{height}"
                for trial in range(repeats):
                    orders = ["logical", "shuffled"]
                    for order in orders if trial % 2 == 0 else reversed(orders):
                        lines, addresses, _ = wider(
                            n, kind, height * width, order, reference=False
                        )
                        gates.write_text("\n".join(lines))
                        queries.write_text("\n".join(map(str, addresses)))
                        for build, exe in (
                            workers if trial % 2 == 0 else reversed(workers)
                        ):
                            status, route, ms, _, rss, raw = run_one(exe, n, *files)
                            assert status in ("ok", "heap guard", "RSS guard"), (
                                height,
                                width,
                                status,
                            )
                            key = (height, width, n, kind)
                            # The physical address generator follows the permutation exactly.
                            assert statuses.setdefault(
                                (*key, build, order), (status, route)
                            ) == (status, route)
                            if raw is not None:
                                assert amplitudes.setdefault(key, raw) == raw, (
                                    key,
                                    order,
                                    trial,
                                )
                            rows.append(
                                dict(
                                    build=build,
                                    height=height,
                                    width=width,
                                    qubits=n,
                                    family=kind,
                                    gates=len(lines),
                                    order=order,
                                    trial=trial + 1,
                                    status=status,
                                    route=route,
                                    public_ms=ms,
                                    peak_MiB=round(rss, 4),
                                    max_relative_error="",
                                    digest=sha256(raw).hexdigest() if raw else "",
                                )
                            )
                print(height, width, kind, status, flush=True)
    print("All timed workers finished. Verifying amplitudes independently.", flush=True)
    for (height, width, n, kind), raw in amplitudes.items():
        lines, addresses, _ = wider(n, kind, height * width, "logical", reference=False)
        phase = [0] * n
        for line in lines:
            if line.startswith("T "):
                phase[int(line[2:])] += 1
        refs = {
            a: grid_reference(height, width, phase, a, kind.startswith("complement-"))
            for a in dict.fromkeys(addresses)
        }
        if (height, width) == (6, 10):
            _, _, legacy = wider(n, kind, height * width, "logical")
            assert list(legacy) == [refs[a] for a in addresses]
        values = [complex(*p) for p in struct.iter_unpack("<dd", raw)]
        assert len(values) == len(addresses)
        relative = []
        for val, addr in zip(values, addresses):
            ref = refs[addr]
            if ref == 0:
                assert val == 0
            else:
                relative.append(abs((val - ref) / ref))
        worst = max(relative, default=0)
        assert worst < 1e-12, (height, width, kind, worst)
        for row in rows:
            if row["status"] == "ok" and (
                row["height"],
                row["width"],
                row["qubits"],
                row["family"],
            ) == (
                height,
                width,
                n,
                kind,
            ):
                row["max_relative_error"] = worst
        print("verified", height, width, kind, worst, flush=True)
    with output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    sweep(args.before.resolve(), args.after.resolve(), args.output, args.repeats)
