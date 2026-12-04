"""Draw whole-register Born shots via public prefix amplitudes, checking every branch."""

import argparse
import csv
import math
import random
import re
import struct
import tempfile
from decimal import Decimal, localcontext
from pathlib import Path

from bench import add, ONE, ZERO, run_one
from frontier_trials import wider


def advance(table, q, row, phase, bit):
    following = {}
    for key, z in table.items():
        rest = key & ~(1 << q)
        following[rest] = add(following.get(rest, ZERO), z)
        k = (phase + 4 * (bit ^ ((key >> q) & 1))) % 8
        shifted = tuple(
            z[(s - k) % 4] * (-1 if (s - k) % 8 >= 4 else 1) for s in range(4)
        )
        dest = rest ^ row
        following[dest] = add(following.get(dest, ZERO), shifted)
    return following


def weight(table):
    # Sum |a + b*w + c*w^2 + d*w^3|^2, represented by A+B*sqrt(2).
    a_sum = b_sum = 0
    for a, b, c, d in table.values():
        a_sum += a * a + b * b + c * c + d * d
        b_sum += a * b + b * c + c * d - d * a
    return a_sum, b_sum


def positive(a, b):
    if a >= 0 and b >= 0:
        return a + b > 0
    if a <= 0 and b <= 0:
        return False
    return a * a > 2 * b * b if a > 0 else 2 * b * b > a * a


def approx(pair):
    with localcontext() as ctx:
        ctx.prec = 160
        return float(Decimal(pair[0]) + Decimal(2).sqrt() * pair[1])


def representatives(adj, h):
    # Independent columns in the cut span all distinct characters on the prefix.
    pivots, reps = {}, [0]
    for j in range(h, len(adj)):
        col = adj[j] & ((1 << h) - 1)
        while col:
            p = col.bit_length() - 1
            if p not in pivots:
                pivots[p] = col
                reps += [v | (1 << j) for v in reps]
                break
            col ^= pivots[p]
    return reps


def physical(x, wires):
    result = 0
    while x:
        bit = x & -x
        result |= 1 << wires[bit.bit_length() - 1]
        x -= bit
    return result


def grid_shape(name, qubits):
    match = re.fullmatch(r"(complement-)?grid([1-9]\d*)(?:x([1-9]\d*))?", name)
    if not match:
        raise ValueError(f"expected gridROWSxCOLUMNS or its complement, got {name!r}")
    complement, rows, columns = match.groups()
    rows, columns = int(rows), int(columns or 10)
    # Bound the independent character table and keep squared binary64
    # amplitudes and the reference's integer-to-float conversion in range.
    if rows > 10 or not 1 <= qubits <= 256 or rows * columns > qubits:
        raise ValueError(
            "use at most 10 rows and 256 qubits, including the entire core"
        )
    return f"{complement or ''}grid{rows}", rows * columns


def run_case(exe, name, order, seeds, directory, n=160):
    family, core = grid_shape(name, n)
    gates, _, _ = wider(n, family, core, order)
    wires = [int(g.split()[1]) for g in gates[-n:]]
    assert gates[-n:] == [f"H {q}" for q in wires]
    inverse = {w: q for q, w in enumerate(wires)}
    phases, adj = [0] * n, [0] * n
    for gate in gates[n:-n]:
        kind, *qs = gate.split()
        i = inverse[int(qs[0])]
        if kind == "T":
            phases[i] += 1
        else:
            assert kind == "CZ"
            j = inverse[int(qs[1])]
            adj[i] ^= 1 << j
            adj[j] ^= 1 << i
    g, queries, out = [directory / i for i in ("g", "q", "out")]
    streams = [random.Random(s) for s in seeds]
    ref = [{0: ONE} for _ in seeds]
    outputs = [0] * len(seeds)
    max_cond = max_rel = peak = 0.0
    max_rank = probes = 0
    for q in range(n):
        h = q + 1
        reps = representatives(adj, h)
        rank = len(reps).bit_length() - 1
        assert len(reps) == 1 << rank
        max_rank = max(max_rank, rank)
        keys = [
            physical(prefix | (b << q) | r, wires)
            for prefix in outputs
            for b in (0, 1)
            for r in reps
        ]
        g.write_text("\n".join(gates[: len(gates) - n + h]))
        queries.write_text("\n".join(map(str, keys)))
        status, route, _, _, rss, raw = run_one(exe, n, g, queries, out)
        if status != "ok":
            raise RuntimeError(f"{name} {order} h={h} queries={len(keys)} {status}")
        probes += len(keys)
        peak = max(peak, rss)
        vals = [complex(x, y) for x, y in struct.iter_unpack("<dd", raw)]
        assert len(vals) == len(keys)
        for s in range(len(seeds)):
            options = [
                advance(ref[s], q, adj[q] & ~((1 << h) - 1), phases[q], b)
                for b in (0, 1)
            ]
            exact = list(map(weight, options))
            prob = []
            for b in (0, 1):
                start = (2 * s + b) * len(reps)
                p = math.ldexp(
                    math.fsum(
                        z.real * z.real + z.imag * z.imag
                        for z in vals[start : start + len(reps)]
                    ),
                    n - h - rank,
                )
                p_ref = math.ldexp(approx(exact[b]), -2 * h)
                rel = abs(p / p_ref - 1) if p_ref else abs(p)
                assert rel < 3e-12, (name, s, h, b, p, p_ref, route)
                max_rel = max(max_rel, rel)
                prob.append(p)
            denom = tuple(exact[0][i] + exact[1][i] for i in range(2))
            assert denom == tuple(4 * coefficient for coefficient in weight(ref[s]))
            public_p0 = prob[0] / sum(prob)
            max_cond = max(max_cond, abs(public_p0 - approx(exact[0]) / approx(denom)))
            u = streams[s].getrandbits(64)
            numerator, denominator = public_p0.as_integer_ratio()
            public_bit = int(u * denominator >= numerator << 64)
            threshold = tuple((exact[0][i] << 64) - u * denom[i] for i in range(2))
            exact_bit = int(not positive(*threshold))
            assert public_bit == exact_bit, (name, order, q, seeds[s])
            outputs[s] |= public_bit << q
            ref[s] = options[exact_bit]
    return [
        (
            name,
            order,
            seed,
            n,
            format(y, f"0{(n + 3) // 4}x"),
            format(physical(y, wires), f"0{(n + 3) // 4}x"),
            max_rank,
            probes,
            max_cond,
            max_rel,
            peak,
        )
        for seed, y in zip(seeds, outputs)
    ]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("worker", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--seeds", type=int, nargs="+", default=[137, 311, 9084, 2718])
    p.add_argument(
        "--cases",
        nargs="+",
        default=["grid6", "complement-grid6"],
        help="gridROWSxCOLUMNS or complement-gridROWSxCOLUMNS (default 10 columns)",
    )
    p.add_argument("--qubits", type=int, default=160, help="core plus exterior wires")
    p.add_argument(
        "--orders",
        nargs="+",
        choices=["logical", "shuffled"],
        default=["logical", "shuffled"],
    )
    args = p.parse_args()
    try:
        for name in args.cases:
            grid_shape(name, args.qubits)
    except ValueError as error:
        p.error(str(error))
    if len(set(args.seeds)) != len(args.seeds):
        p.error("each seed must be distinct")
    with tempfile.TemporaryDirectory() as t, args.output.open("w", newline="") as dest:
        writer = csv.writer(dest, lineterminator="\n")
        writer.writerow(
            "graph order seed measured_bits logical_shot_hex physical_shot_hex max_rank batch_amplitude_positions batch_max_conditional_abs_error batch_max_prefix_mass_relative_error batch_peak_worker_MiB".split()
        )
        seen = {}
        for name in args.cases:
            for order in args.orders:
                results = run_case(
                    args.worker.resolve(), name, order, args.seeds, Path(t), args.qubits
                )
                for row in results:
                    assert seen.setdefault((name, row[2]), row[4]) == row[4]
                writer.writerows(results)
                dest.flush()
                print(name, order, len(results), results[0][-4:], flush=True)
