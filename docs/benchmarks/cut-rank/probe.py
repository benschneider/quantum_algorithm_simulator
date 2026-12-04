"""Exact linear-cut dynamic program for H / CZ,T / H graph-phase amplitudes."""

import cmath
import csv
import math
import random
import statistics
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
from run import build, measured

ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
WIDTH_LIMIT = 10


def graph(n, family, seed):
    rng = random.Random(seed)
    labels = [rng.randrange(1, 16) for _ in range(n)]
    rows = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if family == "random":
                edge = rng.getrandbits(1)
            elif family == "matching":
                edge = i == j - n // 2
            elif family == "rank4":
                edge = i < n // 2 <= j and (labels[i] & labels[j]).bit_count() % 2
            else:
                raise ValueError(family)
            if edge:
                rows[i] |= 1 << j
    return rows


def interleave(rows):
    n = len(rows)
    order = [q for pair in zip(range(n // 2), range(n // 2, n)) for q in pair]
    dest = {q: k for k, q in enumerate(order)}
    result = [0] * n
    for i, row in enumerate(rows):
        for j in range(i + 1, n):
            if row >> j & 1:
                a, b = sorted((dest[i], dest[j]))
                result[a] |= 1 << b
    return result, order


def cut_width(rows):
    # Row space of the binary adjacency matrix from visited to remaining wires.
    basis = {}
    peak = 0
    for i, row in enumerate(rows):
        next_basis = {}
        for value in [*basis.values(), row]:
            value &= -2 << i
            while value:
                p = value.bit_length() - 1
                if p not in next_basis:
                    next_basis[p] = value
                    break
                value ^= next_basis[p]
        basis = next_basis
        peak = max(peak, len(basis))
    return peak


def numerator(rows, phases, address):
    # Each key describes the outstanding CZ parity on every remaining wire.
    # All partial assignments with the same key have identical future phases.
    table = {0: ONE}
    peak = 1
    for i, neighbors in enumerate(rows):
        following = {}
        for parity, value in table.items():
            rest = parity & ~(1 << i)
            exponent = (phases[i] + 4 * ((parity ^ address) >> i & 1)) % 8
            digit = exponent % 4
            signed = tuple(-v for v in value[4 - digit :]) + value[: 4 - digit]
            if exponent >= 4:
                signed = tuple(-v for v in signed)
            for key, term in ((rest, value), (rest ^ neighbors, signed)):
                old = following.get(key)
                following[key] = (
                    term if old is None else tuple(a + b for a, b in zip(old, term))
                )
        table = following
        peak = max(peak, len(table))
    return table[0], peak


def exhaustive(rows, phases, address):
    counts = [0] * 8
    for x in range(1 << len(rows)):
        angle = 4 * (x & address).bit_count()
        for i, row in enumerate(rows):
            if x >> i & 1:
                angle += phases[i] + 4 * (x & row).bit_count()
        counts[angle % 8] += 1
    return tuple(counts[k] - counts[k + 4] for k in range(4))


def multiply(left, right):
    result = [0] * 4
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            k = i + j
            result[k % 4] += a * b if k < 4 else -a * b
    return tuple(result)


def bipartite_reference(labels, phases, address):
    # Walsh identity on the four latent bits. Each half factors into a
    # product of single-wire polynomials. No cut table or wire sweep is used.
    halves = []
    for side in range(2):
        terms = []
        for t in range(16):
            term = ONE
            for q in range(side * len(labels) // 2, (side + 1) * len(labels) // 2):
                phase = phases[q]
                sign = (-1) ** (((labels[q] & t).bit_count() + (address >> q & 1)) % 2)
                factor = list(ONE)
                factor[phase] += sign
                term = multiply(term, factor)
            terms.append(term)
        halves.append(terms)
    result = [0] * 4
    for i, left in enumerate(halves[0]):
        for j, right in enumerate(halves[1]):
            sign = (-1) ** ((i & j).bit_count() % 2)
            for k, v in enumerate(multiply(left, right)):
                result[k] += sign * v
    assert all(v % 16 == 0 for v in result)
    return [v // 16 for v in result]


def amplitude(coeffs, n):
    a, b, c, d = (v / (1 << n) for v in coeffs)
    return complex(a + (b - d) * math.sqrt(0.5), c + (b + d) * math.sqrt(0.5))


def gate_lines(rows, phases):
    n = len(rows)
    lines = [f"H {q}" for q in range(n)]
    for i, row in enumerate(rows):
        lines += [f"CZ {i} {j}" for j in range(i + 1, n) if row >> j & 1]
        lines += [f"T {i}"] * phases[i]
    return lines + [f"H {q}" for q in range(n)]


def run(dest):
    import numpy as np

    with tempfile.TemporaryDirectory() as folder, dest.open("w", newline="") as fp:
        temp = Path(folder)
        worker = build(temp, HERE / "lookup.rs")
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(
            "wires family seed order CZ cut_rank peak_keys queries rank_ms exact_ms auto_ms auto_route max_error".split()
        )
        for family in ("matching", "rank4", "random"):
            for n in (8, 16, 18, 20, 22, 32, 64, 128):
                for seed in (42, 159):
                    rows = graph(n, family, seed)
                    rng = random.Random(n + seed)
                    phase = [1 if rng.random() < 0.75 else 0 for _ in rows]
                    addresses = (
                        list(range(1 << n))
                        if n == 8
                        else [0, (1 << n) - 1, rng.getrandbits(n), rng.getrandbits(n)]
                    )
                    native = None
                    route = auto_ms = ""
                    if n <= 22:
                        gates, queries, output = (
                            temp / k for k in ("gates", "queries", "out")
                        )
                        gates.write_text("\n".join(gate_lines(rows, phase)))
                        queries.write_text("\n".join(map(str, addresses)))
                        runs = [
                            measured([worker, n, gates, queries, output], 1)[0]
                            for _ in range(3)
                        ]
                        route = runs[0][0]
                        auto_ms = statistics.median(float(r[1]) for r in runs)
                        native = np.fromfile(output, dtype="<c16")
                        assert len(native) == len(addresses)
                    wide_reference = None
                    if family == "rank4":
                        label_rng = random.Random(seed)
                        labels = [label_rng.randrange(1, 16) for _ in rows]
                        wide_reference = [
                            tuple(bipartite_reference(labels, phase, x))
                            for x in addresses
                        ]
                    reference = None
                    for label, graph_rows, order in (
                        ("wire", rows, list(range(n))),
                        ("interleaved", *interleave(rows)),
                    ):
                        t = time.perf_counter()
                        width = cut_width(graph_rows)
                        rank_ms = (time.perf_counter() - t) * 1000
                        peak = exact_ms = error = ""
                        if width <= WIDTH_LIMIT:
                            local_phase = [phase[q] for q in order]
                            local_addresses = [
                                sum(((x >> q) & 1) << i for i, q in enumerate(order))
                                for x in addresses
                            ]
                            durations = []
                            for _ in range(3):
                                t = time.perf_counter()
                                values = [
                                    numerator(graph_rows, local_phase, x)
                                    for x in local_addresses
                                ]
                                durations.append(1000 * (time.perf_counter() - t))
                            exact_ms = statistics.median(durations)
                            coeffs = [v for v, _ in values]
                            peak = max(p for _, p in values)
                            assert peak == 1 << width
                            if wide_reference is not None:
                                assert coeffs == wide_reference
                            if reference is not None:
                                assert coeffs == reference
                            reference = coeffs
                            if n == 8:
                                assert coeffs == [
                                    exhaustive(rows, phase, x) for x in addresses
                                ]
                            if family == "matching":
                                # The authored circuit separates into n/2 independent pairs.
                                for x, v in zip(addresses, coeffs):
                                    expected = 1 + 0j
                                    for i in range(n // 2):
                                        j = i + n // 2
                                        a, b = (
                                            cmath.exp(1j * math.pi * phase[q] / 4)
                                            * (-1) ** (x >> q & 1)
                                            for q in (i, j)
                                        )
                                        expected *= (1 + a + b - a * b) / 4
                                    assert (
                                        abs(amplitude(v, n) - expected)
                                        <= 1e-12 * abs(expected) + 1e-30
                                    )
                            if native is not None:
                                error = max(
                                    abs(a - amplitude(v, n))
                                    for a, v in zip(native, coeffs)
                                )
                                assert error < 1e-7, (n, family, seed, width, error)
                        writer.writerow(
                            [
                                n,
                                family,
                                seed,
                                label,
                                sum(r.bit_count() for r in rows),
                                width,
                                peak,
                                len(addresses),
                                rank_ms,
                                exact_ms,
                                auto_ms,
                                route,
                                error,
                            ]
                        )
                        fp.flush()


if __name__ == "__main__":
    run(Path(sys.argv[1]))
