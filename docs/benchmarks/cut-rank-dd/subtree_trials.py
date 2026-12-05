"""Compare public readout workers on identical tree-phase programs and physical queries."""

import argparse
import csv
import hashlib
import random
import math
import struct
import tempfile
from pathlib import Path

import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cut-rank-tree" / "wide-public"))
from bench import fixture, run_one, normalized, linear_reference  # noqa: E402


def controls():
    for n in (256, 1024, 2048):
        yield n, "star", "shuffled", 6
    for n in (256, 1024):
        yield n, "hierarchy", "shuffled", 6
    for kind in ("star", "hierarchy"):
        for qs in (1, 96):
            yield 256, kind, "logical", qs
    for kind in ("star-h5", "partial", "pairs"):
        yield 256, kind, "shuffled", 6
    yield 256, "random-star", "logical", 96
    yield 256, "twins", "shuffled", 6
    yield 160, "connected-p4", "shuffled", 6
    yield 160, "comb", "logical", 96
    for h in (12, 24, 32, 48, 64, 96):
        yield 256, f"star-h{h}", "logical", 6


def program(n, kind, order, qs):
    rng = random.Random(n + qs)
    if kind == "random-star":
        edges = [(0, j) for j in range(1, n)]
        phases = [rng.randrange(8) for _ in range(n)]
        gates = [f"H {q}" for q in range(n)]
        gates += [f"CZ {a} {b}" for a, b in edges]
        gates += [f"T {q}" for q in range(n) for _ in range(phases[q])]
        gates += [f"H {q}" for q in range(n)]
        # Visit the hub last for a width-one independent signed sum.
        rows = [1 << (n - 1)] * (n - 1) + [0]
        addresses = [0, 1, (1 << n) - 1, rng.getrandbits(n)]
        oracle = []
        for a in addresses:
            y = (a >> 1) | ((a & 1) << (n - 1))
            coeffs = linear_reference(rows, phases[1:] + phases[:1], [True] * n, y)
            oracle.append(normalized(coeffs, 2 * n))
    elif kind == "comb":
        # A threshold graph with alternating join/union. Its long asymmetric
        # decomposition offers little sibling reuse. The other wires are idle.
        active = 47
        rows = [
            sum(1 << j for j in range(i + 1, active) if j % 2 == 0)
            for i in range(active)
        ]
        phases = [rng.randrange(8) for _ in rows]
        gates = [f"H {q}" for q in range(active)]
        gates += [
            f"CZ {i} {j}"
            for i in range(active)
            for j in range(i + 1, active)
            if rows[i] >> j & 1
        ]
        gates += [f"T {q}" for q in range(active) for _ in range(phases[q])]
        gates += [f"H {q}" for q in range(active)]
        addresses = [0, 1, (1 << active) - 1] + [
            rng.getrandbits(active) for _ in range(qs - 3)
        ]
        oracle = [
            normalized(linear_reference(rows, phases, [True] * active, a), 2 * active)
            for a in addresses
        ]
    else:
        gates, addresses, oracle, _, _ = fixture(n, kind, order)
    if qs > len(addresses):
        addresses += [rng.getrandbits(n) for _ in range(qs - len(addresses))]
    return gates, addresses[:qs], oracle[:qs]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("direct", type=Path)
    parser.add_argument("values", type=Path)
    parser.add_argument("shared", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--trials", type=int, default=5)
    arg = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp, arg.output.open("w") as f:
        folder = Path(temp)
        gps, qs, dest = [folder / k for k in ("gates", "queries", "answers")]
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "wires family order queries trial method route ms rss_MiB digest".split()
        )
        for n, family, order, q in controls():
            gates, addresses, expected = program(n, family, order, q)
            gps.write_text("\n".join(gates))
            qs.write_text("\n".join(map(str, addresses)))
            exact = None
            for trial in range(arg.trials):
                methods = [
                    ("direct", arg.direct),
                    ("values", arg.values),
                    ("shared", arg.shared),
                ]
                offset = trial % len(methods)
                methods = methods[offset:] + methods[:offset]
                if trial // len(methods) % 2:
                    methods.reverse()
                for method, exe in methods:
                    status, route, ms, _, rss, data = run_one(exe, n, gps, qs, dest)
                    assert status == "ok", (family, status)
                    if exact is None:
                        exact = data
                        checked = [complex(*z) for z in struct.iter_unpack("<dd", data)]
                        assert len(checked) == q
                        for want, got in zip(expected, checked):
                            if want == 0j:
                                assert got == 0j, (family, want, got)
                            else:
                                assert abs(want - got) <= max(
                                    1e-11 * abs(want), 4 * math.ulp(abs(want))
                                ), (family, want, got)
                    assert data == exact, (n, family, order, q, trial, method)
                    writer.writerow(
                        [
                            n,
                            family,
                            order,
                            q,
                            trial,
                            method,
                            route,
                            ms,
                            round(rss, 4),
                            hashlib.sha256(data).hexdigest(),
                        ]
                    )
            f.flush()


if __name__ == "__main__":
    main()
