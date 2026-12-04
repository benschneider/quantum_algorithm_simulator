"""Matched public lookup before/after changing the variable order."""

import argparse
import csv
import hashlib
import random
import struct
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "cut-rank"))
from native_trials import build_guarded, exact_partial, run_one, to_complex
from probe import graph, gate_lines, multiply, ONE, ZERO


def cases():
    for n in (64, 128):
        for seed in (42, 159):
            for family, order, partial in (
                ("join-union", "logical", False),
                ("join-union", "shuffled", False),
                ("join-union", "shuffled", True),
                ("rank4", "logical", False),
                ("pairs", "logical", False),
                ("random", "logical", False),
            ):
                yield n, seed, family, order, partial


def fixture(n, seed, family, order, partial):
    rng = random.Random(seed)
    levels = n.bit_length() - 1
    join = lambda h: (levels - h) % 2 == 0
    if family == "join-union":
        rows = [
            sum(1 << j for j in range(i + 1, n) if join((i ^ j).bit_length()))
            for i in range(n)
        ]
    else:
        rows = graph(n, "matching" if family == "pairs" else family, seed)
    wire = list(range(n))
    if order == "shuffled":
        rng.shuffle(wire)
    phase = [2 * rng.randrange(4) + 1 for _ in range(n)]
    addresses = [0, 1, (1 << n) - 1, rng.getrandbits(n)]
    free = [not partial or i % 4 != 0 for i in range(n)]

    def remap(x):
        return sum(((x >> i) & 1) << q for i, q in enumerate(wire))

    gates = [
        " ".join([op, *[str(wire[int(q)]) for q in qs]])
        for line in gate_lines(rows, phase)[:-n]
        for op, *qs in [line.split()]
    ]
    gates.extend(f"H {wire[i]}" for i in range(n) if free[i])

    def add(a, b, sign=1):
        return tuple(x + sign * y for x, y in zip(a, b))

    def reference(y):
        # Sum even/odd assignment parity separately. A complete join between
        # two modules contributes a minus sign iff both parities are odd.
        def merge(left, right, joined):
            a, b = left
            c, d = right
            return (
                add(multiply(a, c), multiply(b, d), -1 if joined else 1),
                add(multiply(a, d), multiply(b, c)),
            )

        def leaf(i):
            bit = y >> i & 1
            exp = (phase[i] + 4 * (bit if free[i] else 0)) % 8
            z = tuple((1 if exp < 4 else -1) if p == exp % 4 else 0 for p in range(4))
            if free[i]:
                return ONE, z
            return (ZERO, z) if bit else (ONE, ZERO)

        if family == "join-union":
            layer = [leaf(i) for i in range(n)]
            for h in range(1, levels + 1):
                layer = [merge(a, b, join(h)) for a, b in zip(layer[::2], layer[1::2])]
            result = add(*layer[0])
        elif family == "pairs":
            result = ONE
            for i in range(n // 2):
                result = multiply(result, add(*merge(leaf(i), leaf(i + n // 2), True)))
        elif family == "rank4":
            # Walsh reference supports powers in 0..3 directly. Reduce the
            # high bit into the queried sign before factoring the two halves.
            labels_rng = random.Random(seed)
            labels = [labels_rng.randrange(1, 16) for _ in range(n)]
            shifted = y ^ sum((x >> 2) << i for i, x in enumerate(phase))
            result = exact_partial(labels, [x & 3 for x in phase], shifted, n)
        else:
            return None
        return to_complex(result, n + sum(free))

    return gates, list(map(remap, addresses)), list(map(reference, addresses))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--build", type=Path)
    p.add_argument("--before", type=Path)
    p.add_argument("--after", type=Path)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    if args.build:
        build_guarded(args.build)
        return
    with tempfile.TemporaryDirectory() as temp, args.output.open("w", newline="") as f:
        folder = Path(temp)
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "wires seed family order partial gates trial build status route public_ms peak_MiB max_abs max_rel digest".split()
        )
        for n, seed, family, order, partial in cases():
            gates, queries, expected = fixture(n, seed, family, order, partial)
            (folder / "g").write_text("\n".join(gates))
            (folder / "q").write_text("\n".join(map(str, queries)))
            builds = [("before", args.before), ("after", args.after)]
            for trial in range(3):
                before_digest = None
                for name, exe in builds[:: 1 if trial % 2 == 0 else -1]:
                    status, route, ms, _, rss, raw = run_one(
                        exe.resolve(), n, folder / "g", folder / "q", folder / "out"
                    )
                    err = rel = digest = ""
                    if raw is not None:
                        vals = [
                            complex(a, b) for a, b in struct.iter_unpack("<dd", raw)
                        ]
                        assert len(vals) == len(expected) and None not in expected
                        err = max(abs(v - z) for v, z in zip(vals, expected))
                        rel = max(
                            (abs((v - z) / z) for v, z in zip(vals, expected) if z),
                            default=0,
                        )
                        assert all(
                            abs(v - z)
                            <= 1e-12 * max(abs(z), max(map(abs, expected)) * 1e-12)
                            for v, z in zip(vals, expected)
                        ), (name, family, n, vals, expected)
                        digest = hashlib.sha256(raw).hexdigest()
                        if before_digest is not None:
                            assert before_digest == digest
                        before_digest = digest
                    if name == "after":
                        assert (status != "ok") == (family == "random"), (
                            n,
                            seed,
                            family,
                            status,
                        )
                    w.writerow(
                        [
                            n,
                            seed,
                            family,
                            order,
                            int(partial),
                            len(gates),
                            trial + 1,
                            name,
                            status,
                            route,
                            ms,
                            rss,
                            err,
                            rel,
                            digest,
                        ]
                    )
                    f.flush()


if __name__ == "__main__":
    main()
