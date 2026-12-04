"""Matched public amplitude lookups on discoverable tree graphs and fallback controls."""

import argparse
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(HERE.parents[1] / "cut-rank"))
from native_trials import run_one  # noqa: E402
from probe import ONE, ZERO, multiply  # noqa: E402


def build(core, folder):
    folder.mkdir(parents=True, exist_ok=True)
    target = folder.resolve() / "target"
    result = subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--locked",
            "--offline",
            "--lib",
            "--features",
            "quadratic-stabilizer-index",
            "--message-format=json-render-diagnostics",
            "--manifest-path",
            core / "Cargo.toml",
            "--target-dir",
            target,
        ],
        capture_output=True,
        text=True,
    )
    if result.returncode:
        raise RuntimeError(result.stderr + result.stdout[-3000:])
    artifacts = [json.loads(line) for line in result.stdout.splitlines()]
    libs = {
        a["target"]["name"]: p
        for a in artifacts
        if a["reason"] == "compiler-artifact"
        for p in a["filenames"]
        if p.endswith(".rlib")
    }
    subprocess.run(
        [
            "rustc",
            "--edition=2021",
            "-C",
            "opt-level=3",
            HERE / "lookup.rs",
            "-L",
            f"dependency={target}/release/deps",
            "--extern",
            f"quantsim_core={libs['quantsim_core']}",
            "--extern",
            f"libc={libs['libc']}",
            "-o",
            folder / "worker",
        ],
        check=True,
    )


def add(a, b, sign=1):
    return tuple(v + sign * w for v, w in zip(a, b))


def merge(a, b, joined):
    e, o = a
    f, p = b
    return (
        add(multiply(e, f), multiply(o, p), -1 if joined else 1),
        add(multiply(e, p), multiply(o, f)),
    )


def normalized(coeffs, powers):
    # Preserve cancellation even for 2048-bit integer parts. Round only at
    # the end, using Decimal for both the normalizer and the irrational root.
    with localcontext() as ctx:
        ctx.prec = math.ceil(powers * 0.31) + 40
        r = Decimal(2).sqrt()
        a, b, c, d = map(Decimal, coeffs)
        denom = Decimal(1 << (powers // 2)) * (r if powers % 2 else 1)
        return complex((a + (b - d) / r) / denom, (c + (b + d) / r) / denom)


def linear_reference(rows, phases, free, address):
    # Independent wire sweep groups prefixes with the same pending CZ signs.
    # It uses only addition and eighth-root rotation, never a join tree.
    table = {0: ONE}
    for i, row in enumerate(rows):
        bit = (address >> i) & 1
        varying = free[i]
        following = {}
        for key, coeff in table.items():
            rest = key & ~(1 << i)
            if varying or bit == 0:
                following[rest] = add(following.get(rest, ZERO), coeff)
            if varying or bit:
                k = (phases[i] + 4 * (((key >> i) & 1) ^ (bit if varying else 0))) % 8
                shifted = tuple(
                    coeff[(slot - k) % 4] * (1 if (k + (slot - k) % 4) % 8 < 4 else -1)
                    for slot in range(4)
                )
                dest = rest ^ row
                following[dest] = add(following.get(dest, ZERO), shifted)
        table = following
    return table[0]


# Each residual is joined to the independent cloud outside it. Two residuals
# inside the same fixture have no cross edges. The worker only sees CZ gates.
RESIDUALS = {
    "joined-path5": [("path", 5)],
    "two-residuals": [("cycle", 5), ("path", 6)],
    "joined-random8": [("random", 8)],
    "joined-cycle10": [("cycle", 10)],
    "joined-cycle11": [("cycle", 11)],
    "pinned-cycle11": [("cycle", 11)],
}


def residual_graph(shapes, n):
    blocks = []
    start = 0
    edges = []
    for shape, k in shapes:
        local = [(a, a + 1) for a in range(k - 1)]
        if shape == "cycle":
            local.append((0, k - 1))
        elif shape == "random":
            rng = random.Random(455)
            local = [(i, j) for j in range(k) for i in range(j) if rng.randrange(2)]
        blocks.append((start, k, local))
        edges.extend((start + a, start + b) for a, b in local)
        start += k
    edges.extend((i, j) for i in range(start) for j in range(start, n))
    return blocks, edges


def residual_reference(blocks, leaves):
    # Enumerate every local assignment in the known logical modules. For each
    # outside parity, this product sums signs independently in each module.
    start = sum(k for _, k, _ in blocks)
    cloud = (ONE, ZERO)
    for leaf in leaves[start:]:
        cloud = merge(cloud, leaf, False)
    conditional = list(cloud)
    for start, k, edges in blocks:
        local = [ZERO, ZERO]
        for x in range(1 << k):
            term = ONE
            for q in range(k):
                term = multiply(term, leaves[start + q][(x >> q) & 1])
            parity = x.bit_count() & 1
            sign = sum(((x >> a) & (x >> b) & 1) for a, b in edges) & 1
            local[parity] = add(local[parity], term, 1 - 2 * sign)
        for h in range(2):
            conditional[h] = multiply(conditional[h], add(*local, 1 - 2 * h))
    return add(*conditional)


def fixture(n, kind, ordering):
    rng = random.Random(1356)
    phase = [2 * rng.randrange(4) + 1 for _ in range(n)]
    q = [0, 1, (1 << n) - 1, rng.getrandbits(n), 1 << (n - 1), 1]
    wire = list(range(n))
    if ordering == "shuffled":
        random.Random(1709).shuffle(wire)
    levels = n.bit_length() - 1

    def join(h):
        return (levels - h) % 2 == 0

    hierarchical = kind in ("hierarchy", "partial", "twins")
    if hierarchical:
        assert n == 1 << levels
        edges = [
            (i, j) for j in range(n) for i in range(j) if join((i ^ j).bit_length())
        ]
    elif kind in RESIDUALS:
        blocks, edges = residual_graph(RESIDUALS[kind], n)
    elif kind == "pairs":
        edges = [(i, i + 1) for i in range(0, n, 2)]
    elif kind in ("p4", "connected-p4", "projected-p4"):
        edges = [(0, 1), (1, 2), (2, 3)]
        if kind in ("connected-p4", "projected-p4"):
            edges += [(i, j) for i in range(4) for j in range(4, n)]
    elif kind.startswith("star"):
        edges = [(0, j) for j in range(1, n)]
        phase = [1] * n
    else:
        raise ValueError(kind)
    if kind == "twins":
        # Nonadjacent twins 0 and 1 have identical neighborhoods and zero
        # local phase. Flipping both leaves every path weight unchanged.
        assert not join(1)
        phase[:2] = [0, 0]
    free = [kind != "partial" or i % 4 != 0 for i in range(n)]

    if kind == "projected-p4":
        free[1] = False
    if kind == "pinned-cycle11":
        free[0] = False
    if kind.startswith("star-h"):
        h = int(kind.removeprefix("star-h"))
        free = [i < h for i in range(n)]
    if kind.startswith("star-leaves"):
        h = int(kind.removeprefix("star-leaves"))
        free = [1 <= i <= h for i in range(n)]
    rows = [0] * n
    for i, j in edges:
        rows[i] |= 1 << j

    def oracle(y):
        def leaf(i):
            bit = (y >> i) & 1
            e = (phase[i] + 4 * (bit if free[i] else 0)) % 8
            z = tuple((1 if e < 4 else -1) if j == e % 4 else 0 for j in range(4))
            return (ONE, z) if free[i] else ((ZERO, z) if bit else (ONE, ZERO))

        leaves = [leaf(i) for i in range(n)]
        if hierarchical:
            for h in range(1, levels + 1):
                leaves = [
                    merge(a, b, join(h)) for a, b in zip(leaves[::2], leaves[1::2])
                ]
            coeffs = add(*leaves[0])
        elif kind in RESIDUALS:
            coeffs = residual_reference(blocks, leaves)
        elif kind == "pairs":
            coeffs = ONE
            for a, b in zip(leaves[::2], leaves[1::2]):
                coeffs = multiply(coeffs, add(*merge(a, b, True)))
        elif kind.startswith("star"):
            # Independent sum conditioned on the hub bit.
            off, on = leaves[0]
            for a, b in leaves[1:]:
                off = multiply(off, add(a, b))
                on = multiply(on, add(a, b, -1))
            coeffs = add(off, on)
        else:
            # Enumerate all 16 basis paths on the induced four-vertex path.
            coeffs = ZERO
            for assignment in range(16):
                term = ONE
                for i in range(4):
                    term = multiply(term, leaves[i][(assignment >> i) & 1])
                odd = (assignment & (assignment >> 1)).bit_count() % 2
                cross = (
                    -1
                    if kind in ("connected-p4", "projected-p4")
                    and assignment.bit_count() % 2
                    else 1
                )
                for a, b in leaves[4:]:
                    term = multiply(term, add(a, b, cross))
                coeffs = add(coeffs, term, 1 - 2 * odd)
        assert tuple(coeffs) == tuple(linear_reference(rows, phase, free, y)), (
            n,
            kind,
            y,
        )
        return (
            normalized(coeffs, n + sum(free)),
            max(abs(c).bit_length() for c in coeffs),
            not any(coeffs),
        )

    gates = [f"H {q}" for q in wire]
    gates.extend(f"CZ {wire[i]} {wire[j]}" for i, j in edges)
    gates.extend(f"T {wire[i]}" for i in range(n) for _ in range(phase[i]))
    gates.extend(f"H {wire[i]}" for i in range(n) if free[i])
    physical = [sum(((a >> i) & 1) << wire[i] for i in range(n)) for a in q]
    expected, maxbits, exactzeros = zip(*(oracle(a) for a in q))
    if kind == "twins":
        assert expected[1] == 0j and expected[0] != 0j
    return gates, physical, expected, max(maxbits), sum(exactzeros)


def cases():
    for n in (256, 512, 1024):
        for order in ("logical", "shuffled"):
            yield n, "hierarchy", order
    yield 512, "partial", "shuffled"
    yield 256, "twins", "shuffled"
    yield 256, "pairs", "shuffled"
    yield 256, "p4", "shuffled"
    yield 160, "connected-p4", "shuffled"
    yield 160, "projected-p4", "shuffled"
    for h in (1, 2, 5):
        yield 256, f"star-h{h}", "shuffled"
        yield 256, f"star-leaves{h}", "shuffled"
    yield 2048, "star", "shuffled"


def run(builds, destination, repeats, residuals=False, only=()):
    with tempfile.TemporaryDirectory() as d, destination.open("w", newline="") as f:
        path = Path(d)
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "qubits family order gates queries coefficient_bits exact_zeros round_zero trial build status route public_ms peak_MiB max_abs max_rel digest".split()
        )
        fixtures = list(cases())
        if residuals:
            fixtures.extend((160, family, "shuffled") for family in RESIDUALS)
            fixtures.append((160, "joined-cycle10", "logical"))
        if only:
            selected = {f"{n}:{family}:{order}" for n, family, order in fixtures}
            if set(only) - selected:
                raise ValueError(f"unknown fixtures: {set(only) - selected}")
            fixtures = [case for case in fixtures if ":".join(map(str, case)) in only]
        for n, kind, ordering in fixtures:
            gates, addresses, reference, bits, exactzeros = fixture(n, kind, ordering)
            (path / "g").write_text("\n".join(gates))
            (path / "q").write_text("\n".join(map(str, addresses)))
            zeros = sum(v == 0 for v in reference)
            digests = {}
            for trial in range(repeats):
                for name, exe in builds if trial % 2 == 0 else builds[::-1]:
                    status, route, ms, _, rss, raw = run_one(
                        exe, n, path / "g", path / "q", path / "out"
                    )
                    if name == "after":
                        if kind == ("joined-cycle11" if residuals else "connected-p4"):
                            assert status in ("heap guard", "RSS guard"), (
                                n,
                                kind,
                                status,
                                route,
                            )
                        elif kind in ("pairs", "p4", "star-h1", "star-leaves1"):
                            assert (status, route) == ("ok", "Compact"), (
                                n,
                                kind,
                                status,
                                route,
                            )
                        else:
                            assert (status, route) == ("ok", "CutRankTree"), (
                                n,
                                kind,
                                status,
                                route,
                            )
                    absolute = relative = digest = ""
                    if raw is not None:
                        vals = [
                            complex(r, i) for r, i in struct.iter_unpack("<dd", raw)
                        ]
                        assert len(vals) == len(reference) and vals[1] == vals[-1]
                        for val, ref in zip(vals, reference):
                            if ref == 0j:
                                assert val == 0j, (n, kind, val, ref)
                            else:
                                assert abs(val - ref) <= max(
                                    1e-11 * abs(ref), 4 * math.ulp(abs(ref))
                                ), (n, kind, val, ref)
                        absolute = max(abs(v - e) for v, e in zip(vals, reference))
                        relative = max(
                            (abs(v - e) / abs(e) for v, e in zip(vals, reference) if e),
                            default=0,
                        )
                        digest = hashlib.sha256(raw).hexdigest()
                        assert digests.setdefault(name, digest) == digest
                    writer.writerow(
                        [
                            n,
                            kind,
                            ordering,
                            len(gates),
                            len(addresses),
                            bits,
                            exactzeros,
                            zeros,
                            trial + 1,
                            name,
                            status,
                            route,
                            ms,
                            rss,
                            absolute,
                            relative,
                            digest,
                        ]
                    )
                    f.flush()
            if (
                residuals or kind in ("pairs", "p4", "star-h1", "star-leaves1")
            ) and len(digests) == 2:
                assert digests["before"] == digests["after"]
            print(n, kind, ordering, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--build", type=Path)
    p.add_argument("--core", type=Path, default=ROOT / "crates/quantsim_core")
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--only", action="append", default=[], metavar="WIRES:FAMILY:ORDER")
    p.add_argument(
        "--small-residuals",
        action="store_true",
        help="Compare the rank-one tree against the tree with bounded residual enumeration",
    )
    args = p.parse_args()
    if args.build:
        build(args.core.resolve(), args.build.resolve())
    else:
        builds = [
            (k, v.resolve())
            for k, v in (("before", args.before), ("after", args.after))
            if v
        ]
        assert builds and args.output and args.repeats > 0
        run(builds, args.output, args.repeats, args.small_residuals, args.only)
