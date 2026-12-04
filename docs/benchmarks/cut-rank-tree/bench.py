"""Exact CZ/T graph-phase readout on binary cuts and two linear orders."""

import argparse
import csv
import hashlib
import json
import random
import resource
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cut-rank"))
from probe import ONE, ZERO, exhaustive, graph, numerator  # noqa: E402

LIMIT = 10
PAIR_LIMIT = 1 << 16


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def reorder(rows, order):
    pos = {q: i for i, q in enumerate(order)}
    adj = [0] * len(rows)
    for q, r in enumerate(rows):
        for j in bits(r):
            adj[pos[q]] |= 1 << pos[j]
            adj[pos[j]] |= 1 << pos[q]
    return adj


def components(rows, mask, complement):
    groups = []
    remaining = mask
    while remaining:
        todo = remaining & -remaining
        group = 0
        while todo:
            group |= todo
            remaining &= ~todo
            following = 0
            for i in bits(todo):
                following |= ~rows[i] if complement else rows[i]
            todo = following & remaining
        groups.append(group)
    return groups


def balanced(nodes):
    if len(nodes) == 1:
        return nodes[0]
    mid = len(nodes) // 2
    return balanced(nodes[:mid]), balanced(nodes[mid:])


def tree(rows, mask):
    if not mask & (mask - 1):
        return mask.bit_length() - 1
    for complement in (False, True):
        groups = components(rows, mask, complement)
        if len(groups) > 1:
            return balanced([tree(rows, group) for group in groups])
    return balanced(list(bits(mask)))


def leaves(t):
    if isinstance(t, int):
        return [t]
    return leaves(t[0]) + leaves(t[1])


def rank(rows, subset, all_wires):
    basis = {}
    for q in bits(subset):
        value = rows[q] & (all_wires ^ subset)
        while value:
            pivot = value.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


def preflight(rows, t, full):
    if isinstance(t, int):
        mask = 1 << t
        k = int(bool(rows[t]))
        return mask, k, k, 0, 0
    a, ka, wa, pa, ta = preflight(rows, t[0], full)
    b, kb, wb, pb, tb = preflight(rows, t[1], full)
    k = rank(rows, a | b, full)
    pairs = 1 << (ka + kb)
    return a | b, k, max(wa, wb, k), max(pa, pb, pairs), ta + tb + pairs


def shift(value, phase):
    e = phase % 4
    result = tuple(-v for v in value[4 - e :]) + value[: 4 - e]
    return tuple(-v for v in result) if phase & 4 else result


def compile_tree(rows, t):
    # Each key carries one witness assignment for pricing its sibling interaction.
    if isinstance(t, int):
        keys = {0: 0}
        if rows[t]:
            keys[rows[t]] = 1 << t
        return (t, len(keys)), 1 << t, keys
    left, a, ak = compile_tree(rows, t[0])
    right, b, bk = compile_tree(rows, t[1])
    lookup, keys, updates = {}, {}, []
    outside = ~(a | b)
    for p, witness in ak.items():
        dest = []
        for q, other in bk.items():
            future = (p ^ q) & outside
            index = lookup.setdefault(future, len(lookup))
            keys.setdefault(future, witness | other)
            negative = (p & other).bit_count() % 2
            dest.append(~index if negative else index)
        updates.append(dest)
    return (left, right, updates, len(keys)), a | b, keys


def multiply(left, right):
    # Convolution modulo w^4 + 1.
    a, b, c, d = left
    e, f, g, h = right
    return (
        a * e - b * h - c * g - d * f,
        a * f + b * e - c * h - d * g,
        a * g + b * f + c * e - d * h,
        a * h + b * g + c * f + d * e,
    )


def evaluate_tree(plan, phase, y):
    if len(plan) == 2:
        q, count = plan
        one = shift(ONE, phase[q] + 4 * ((y >> q) & 1))
        return [ONE, one] if count == 2 else [tuple(a + b for a, b in zip(ONE, one))]
    left, right, updates, count = plan
    lv, rv = evaluate_tree(left, phase, y), evaluate_tree(right, phase, y)
    out = [list(ZERO) for _ in range(count)]
    for a, row in zip(lv, updates):
        for b, dest in zip(rv, row):
            product = multiply(a, b)
            if dest >= 0:
                for i in range(4):
                    out[dest][i] += product[i]
            else:
                for i in range(4):
                    out[~dest][i] -= product[i]
    return out


def compile_linear(rows, order):
    keys = [0]
    plan = []
    remaining = (1 << len(rows)) - 1
    for i in order:
        bit = 1 << i
        remaining ^= bit
        delta = rows[i] & remaining
        lookup = {}
        ops = []
        for key in keys:
            rest = key & remaining
            lo = lookup.setdefault(rest, len(lookup))
            hi = lookup.setdefault(rest ^ delta, len(lookup))
            ops.append((lo, hi, bool(key & bit)))
        keys = list(lookup)
        plan.append((i, ops, len(keys)))
    return plan


def evaluate_linear(plan, phase, y):
    values = [ONE]
    for q, ops, size in plan:
        out = [list(ZERO) for _ in range(size)]
        angle = phase[q] + 4 * ((y >> q) & 1)
        for value, (lo, hi, minus) in zip(values, ops):
            other = shift(tuple(value), angle ^ (4 if minus else 0))
            for i in range(4):
                out[lo][i] += value[i]
                out[hi][i] += other[i]
        values = out
    return values


def fixture(family, n, seed, order):
    if family == "cotree":
        # Alternating complete joins and disjoint unions in a perfect binary hierarchy.
        rows = [
            sum(1 << j for j in range(i + 1, n) if (i ^ j).bit_length() % 2)
            for i in range(n)
        ]
    else:
        rows = graph(n, family, seed)
    rng = random.Random(n + seed)
    phases = [int(rng.random() < 0.75) for _ in rows]
    ys = [0, (1 << n) - 1, rng.getrandbits(n), rng.getrandbits(n)]
    wires = list(range(n))
    if order == "interleaved":
        wires = [v for pair in zip(wires[: n // 2], wires[n // 2 :]) for v in pair]
    elif order == "shuffled":
        rng.shuffle(wires)
    adj = reorder(rows, wires)
    physical_y = [sum(((y >> q) & 1) << i for i, q in enumerate(wires)) for y in ys]
    return adj, [phases[q] for q in wires], physical_y, rows, phases, ys


def run(family, n, seed, order, method):
    rows, phase, ys, original, original_phase, original_ys = fixture(
        family, n, seed, order
    )
    t0 = time.perf_counter_ns()
    full = (1 << n) - 1
    topology = tree(rows, full) if method != "wire" else None
    if method == "binary":
        _, _, width, largest, work = preflight(rows, topology, full)
    else:
        seq = leaves(topology) if topology else list(range(n))
        remaining = full
        width = work = largest = 0
        basis = {}
        for q in seq:
            remaining ^= 1 << q
            visits = 2 << len(basis)
            work += visits
            largest = max(largest, visits)
            following = {}
            for old in [*basis.values(), rows[q]]:
                value = old & remaining
                while value:
                    pivot = value.bit_length() - 1
                    if pivot not in following:
                        following[pivot] = value
                        break
                    value ^= following[pivot]
            basis = following
            width = max(width, len(basis))
    if width <= LIMIT and largest <= PAIR_LIMIT:
        plan = (
            compile_tree(rows, topology)[0]
            if method == "binary"
            else compile_linear(rows, seq)
        )
        evaluate = evaluate_tree if method == "binary" else evaluate_linear
    else:
        plan = None
    t1 = time.perf_counter_ns()
    results = [] if plan is None else [tuple(evaluate(plan, phase, y)[0]) for y in ys]
    t2 = time.perf_counter_ns()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (
        2**20 if sys.platform == "darwin" else 1024
    )
    if results:
        if n <= 12:
            refs = [exhaustive(original, original_phase, y) for y in original_ys]
        else:
            # A matching has a cheap interleaved parity sweep, irrespective of its physical layout.
            wires = (
                list(range(n))
                if family != "matching"
                else [v for i in range(n // 2) for v in (i, i + n // 2)]
            )
            adj = reorder(original, wires)
            upper = [r & (-2 << i) for i, r in enumerate(adj)]
            refs = [
                numerator(
                    upper,
                    [original_phase[q] for q in wires],
                    sum(((y >> q) & 1) << i for i, q in enumerate(wires)),
                )[0]
                for y in original_ys
            ]
        assert results == refs, (family, n, seed, order, method)
    return [
        width,
        largest,
        work,
        (t1 - t0) / 1e6,
        (t2 - t1) / 1e6,
        (t2 - t0) / 1e6,
        rss,
        len(results),
        hashlib.sha256(str(results).encode()).hexdigest() if results else "",
    ]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--worker", nargs=5)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--output", type=Path)
    p.add_argument("--repeats", type=int, default=3)
    a = p.parse_args()
    if a.verify:
        for family in ("matching", "rank4", "random", "cotree"):
            cases = 0
            for seed in (42, 159):
                for order in ("wire", "shuffled"):
                    rows, phase, _, _, _, _ = fixture(family, 8, seed, order)
                    upper = [r & (-2 << i) for i, r in enumerate(rows)]
                    plan, _, _ = compile_tree(rows, tree(rows, 255))
                    for y in range(256):
                        result = tuple(evaluate_tree(plan, phase, y)[0])
                        assert result == exhaustive(upper, phase, y)
                        cases += 1
            print(f"{family}: {cases} exact numerators")
        return
    if a.worker:
        family, n, seed, order, method = a.worker
        print(json.dumps(run(family, int(n), int(seed), order, method)))
        return
    cases = [
        (family, n, order)
        for family in ("matching", "rank4", "random")
        for n in (8, 22, 64, 128)
        for order in ("wire", "interleaved")
    ]
    cases += [
        ("cotree", n, order)
        for n in (8, 64, 256, 1024)
        for order in ("wire", "shuffled")
    ]
    with a.output.open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            "family wires seed order trial method width max_pairs total_pairs plan_ms contract_ms total_ms peak_MiB checked digest".split()
        )
        for family, n, order in cases:
            for trial in range(a.repeats):
                methods = ["wire", "binary", "tree-order"]
                for method in methods[trial % 3 :] + methods[: trial % 3]:
                    args = [
                        sys.executable,
                        __file__,
                        "--worker",
                        family,
                        str(n),
                        "42",
                        order,
                        method,
                    ]
                    result = json.loads(subprocess.check_output(args))
                    out.writerow([family, n, 42, order, trial + 1, method, *result])
                    f.flush()


if __name__ == "__main__":
    main()
