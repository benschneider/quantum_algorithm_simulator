"""Compare exact parity and weighted decision diagrams on identical ordered cuts."""

import csv
import random
import statistics
import sys
import time
from functools import cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cut-rank"))
from probe import (
    ONE,
    ZERO,
    WIDTH_LIMIT,
    cut_width,
    exhaustive,
    graph,
    interleave,
    numerator,
)


def rotate(value, exponent):
    """Multiply an element of Z[w]/(w^4+1) by w^exponent."""
    i = exponent % 4
    rotated = tuple(-x for x in value[4 - i :]) + value[: 4 - i]
    return tuple(-x for x in rotated) if exponent & 4 else rotated


class Diagram:
    def __init__(self, rows, phase, fixed, values, canonical):
        n = len(rows)
        self.level = [n]  # Terminal 1 has ID 0. A missing branch represents zero.
        self.children = [()]
        self.widths = [set() for _ in rows]
        self.raw_widths = [0] * n
        unique = {}

        @cache
        def visit(i, parity):
            if i == n:
                return (0, 0)
            self.raw_widths[i] += 1
            bit = 1 << i
            rest = parity & ~bit
            edges = [None, None]
            for digit in (0, 1):
                if fixed & bit and digit != bool(values & bit):
                    continue
                child, scalar = visit(i + 1, rest ^ (rows[i] if digit else 0))
                exponent = digit * (phase[i] + 4 * bool(parity & bit))
                edges[digit] = (child, (scalar + exponent) % 8)
            anchor = 0
            if canonical:
                anchor = next(child[1] for child in edges if child is not None)
                edges = [
                    None if child is None else (child[0], (child[1] - anchor) % 8)
                    for child in edges
                ]
            pair = tuple(edges)
            if canonical and pair[0] == pair[1]:
                root = pair[0][0]  # both edges have phase 0 after normalization
            else:
                key = (i, pair)
                root = unique.get(key) if canonical else None
                if root is None:
                    root = len(self.level)
                    self.level.append(i)
                    self.children.append(pair)
                    if canonical:
                        unique[key] = root
            self.widths[i].add(root)
            return (root, anchor)

        self.root, self.scalar = visit(0, 0)
        visit.cache_clear()
        self.peak = max(map(len, self.widths))
        self.raw_peak = max(self.raw_widths)
        self.classes = sum(map(len, self.widths))
        del self.widths, self.raw_widths

    def amplitude_sum(self, signs):
        # A skipped variable has two identical edges. Summing it contributes
        # either 2 or 0 depending on its final-H output digit.
        def weighted(value, phase, start, end):
            if start < end:
                if signs & ((1 << end) - (1 << start)):
                    return ZERO
                value = tuple(v << (end - start) for v in value)
            return rotate(value, phase)

        values = [ONE]
        for i, pair in zip(self.level[1:], self.children[1:]):
            terms = [ZERO, ZERO]
            for bit, child in enumerate(pair):
                if child is not None:
                    node, phase = child
                    phase += 4 * bit * (signs >> i & 1)
                    terms[bit] = weighted(values[node], phase, i + 1, self.level[node])
            values.append(tuple(a + b for a, b in zip(*terms)))
        return weighted(values[self.root], self.scalar, 0, self.level[self.root])


def condition(rows, phases, fixed, values):
    """Substitute fixed bits into the quadratic phase before building any keys."""
    free = [q for q in range(len(rows)) if not (fixed >> q & 1)]
    dest = {q: i for i, q in enumerate(free)}
    r = [0] * len(free)
    p = [phases[q] for q in free]
    constant = sum(phases[q] for q in range(len(rows)) if values >> q & 1)
    for a, row in enumerate(rows):
        while row:
            b = (row & -row).bit_length() - 1
            row &= row - 1
            if a in dest and b in dest:
                r[dest[a]] |= 1 << dest[b]
            elif a in dest:
                p[dest[a]] += 4 * (values >> b & 1)
            elif b in dest:
                p[dest[b]] += 4 * (values >> a & 1)
            else:
                constant += 4 * ((values >> a) & (values >> b) & 1)
    return r, p, free, constant


def project(x, order):
    return sum(((x >> q) & 1) << i for i, q in enumerate(order))


def experiment(writer, n, family, seed, order_name, partial, repeats=3):
    rows = graph(n, family, seed) if family != "flat" else [0] * n
    rng = random.Random(n + seed)
    phases = [int(rng.random() < 0.75) for _ in rows] if family != "flat" else [0] * n
    free = n // 2 if partial else n
    fixed = ((1 << n) - 1) ^ ((1 << free) - 1)
    fixed_value = fixed & int("10" * (n // 2), 2)
    queries = (
        list(range(1 << free))
        if n == 8
        else [0, (1 << free) - 1, rng.getrandbits(free), rng.getrandbits(free)]
    )
    if order_name == "interleaved":
        rows, order = interleave(rows)
        fixed, fixed_value = project(fixed, order), project(fixed_value, order)
        phases = [phases[q] for q in order]
        queries = [project(x, order) for x in queries]

    width = cut_width(rows)
    prefix = [n, family, seed, order_name, free, width, len(queries)]
    if width > WIDTH_LIMIT:
        writer.writerow([*prefix, "rank-cap", *([""] * 11)])
        return
    r, p, free_wires, exponent = condition(rows, phases, fixed, fixed_value)
    checks = [
        rotate(numerator(r, p, project(x, free_wires))[0], exponent) for x in queries
    ]
    if n == 8:
        if not partial:
            assert checks == [exhaustive(rows, phases, x) for x in queries]
        else:
            # Enumerate assignments to the original graph under fixed output bits.
            for address, expected in zip(queries, checks):
                counts = [0] * 8
                for x in range(1 << n):
                    if (x & fixed) != fixed_value:
                        continue
                    degree = 4 * (x & address).bit_count()
                    degree += sum(
                        phases[q] + 4 * (row & x).bit_count()
                        for q, row in enumerate(rows)
                        if x >> q & 1
                    )
                    counts[degree % 8] += 1
                assert tuple(counts[i] - counts[i + 4] for i in range(4)) == expected
    for mode in ("parity", "weighted", "substituted"):
        setup, lookup = [], []
        for _ in range(repeats):
            t = time.perf_counter_ns()
            if mode == "substituted":
                r, p, order, exponent = condition(rows, phases, fixed, fixed_value)
                view = Diagram(r, p, 0, 0, False)
            else:
                view = Diagram(rows, phases, fixed, fixed_value, mode == "weighted")
            t1 = time.perf_counter_ns()
            if mode == "substituted":
                result = [
                    rotate(view.amplitude_sum(project(x, order)), exponent)
                    for x in queries
                ]
            else:
                result = [view.amplitude_sum(x) for x in queries]
            t2 = time.perf_counter_ns()
            assert result == checks
            setup.append((t1 - t) / 1e6)
            lookup.append((t2 - t1) / 1e6)
        # A residual class is its canonical weighted root ID, viewed at this cut;
        # it can persist across multiple cuts when a variable is skipped.
        writer.writerow(
            [
                *prefix,
                mode,
                view.raw_peak,
                view.peak,
                view.classes,
                len(view.level) - 1,
                *[round(v, 5) for v in setup],
                *[round(v, 5) for v in lookup],
                round(statistics.median(a + b for a, b in zip(setup, lookup)), 5),
            ]
        )


def run(path):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "wires family seed order final_h circuit_cut_rank queries method raw_peak class_peak level_classes stored_nodes setup1_ms setup2_ms setup3_ms read1_ms read2_ms read3_ms total_median_ms".split()
        )
        for n in (8, 22, 64, 128):
            for family in ("matching", "rank4", "random"):
                for seed in (42, 159):
                    for order in ("wire", "interleaved"):
                        experiment(writer, n, family, seed, order, False)
                        f.flush()
        for n in (8, 22, 128):
            for family in ("rank4", "flat"):
                experiment(writer, n, family, 42, "wire", family == "rank4")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
