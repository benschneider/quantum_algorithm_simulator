"""Exact H / reversible predicate / H output amplitudes from Boolean constraints."""

import argparse
import csv
from itertools import product
from pathlib import Path
import random
import statistics
import time

import sympy as sp


def circuit(n, family):
    """Body gates act from data controls into zero-initialized ancillas."""
    gates, outputs = [], []

    def predicate(terms, bit):
        target = n + len(outputs)
        outputs.append(bit)
        gates.extend((*controls, target) for controls in terms)

    for i in range(0, n, 3):
        a, b, c = i, i + 1, i + 2
        if family == "affine":
            predicate([(a,), (b,)], 0)
            predicate([(b,), (c,)], 1)
        elif family == "products":
            predicate([(a, b)], 1)
        elif family == "implications":
            # a => b, b => c, and c => !a force a=0 without an initial unit.
            predicate([(a,), (a, b)], 0)
            predicate([(b,), (b, c)], 0)
            predicate([(a, c)], 0)
            if i:
                predicate([(i - 1, c)], 0)
        elif family == "mixed-quadratic":
            # Parity of two overlapping products on three data wires.
            predicate([(a, b), (b, c)], 0)
            if i:
                predicate([(i - 1, a), (b, c)], 0)
        else:
            raise ValueError(family)
    return gates, outputs


def lower(n, gates, outputs):
    # A monomial is the mask of its data wires. The empty monomial is 1.
    equations = [{0} if bit else set() for bit in outputs]
    for *controls, target in gates:
        equations[target - n] ^= {sum(1 << q for q in controls)}
    return equations


def affine_basis(equations):
    # Cancel equal higher-degree terms before extracting affine consequences.
    pivots = {}
    for eq in equations:
        row = set(eq)
        while row:
            pivot = max(row, key=lambda m: (m.bit_count(), m))
            if pivot == 0:
                return None
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return {p: row for p, row in pivots.items() if p.bit_count() == 1}


def implication_units(n, equations):
    # Each forbidden two-wire assignment gives two literal implications.
    edges = [[] for _ in range(2 * n)]
    for eq in equations:
        active = 0
        for monomial in eq:
            active |= monomial
        bits = [q for q in range(n) if active >> q & 1]
        if len(bits) != 2:
            continue
        i, j = bits
        for a, b in product(range(2), repeat=2):
            x = (a << i) | (b << j)
            if sum((x & m) == m for m in eq) % 2:
                edges[2 * i + a].append(2 * j + 1 - b)
                edges[2 * j + b].append(2 * i + 1 - a)
    units = []
    for literal in range(2 * n):
        stack = [literal]
        seen = set()
        while stack:
            q = stack.pop()
            if q in seen:
                continue
            seen.add(q)
            stack.extend(edges[q])
        if literal ^ 1 in seen:
            unit = {1 << (literal // 2)}
            if not (literal & 1):
                unit.add(0)
            units.append(unit)
    return units


def groebner_linear(n, equations):
    variables = sp.symbols(f"x:{n}")
    system = [
        sum(sp.prod(v for q, v in enumerate(variables) if m >> q & 1) for m in eq)
        for eq in equations
    ]
    system.extend(x * x + x for x in variables)
    basis = sp.groebner(system, *variables, modulus=2, order="grevlex")
    # Retain only new linear equations. The original predicates are still
    # enforced, so every satisfying assignment gets its original phase.
    result = []
    for poly in basis.polys:
        if poly.total_degree() <= 1:
            result.append(
                {sum(e << q for q, e in enumerate(p)) for p, _ in poly.terms()}
            )
    return result


def variable_pattern(q, free):
    half = 1 << q
    word = ((1 << half) - 1) << half
    stride = 2 * half
    while stride < 1 << free:
        word |= word << stride
        stride *= 2
    return word


def prepare(n, gates, outputs, method):
    equations = lower(n, gates, outputs)
    if method == "groebner":
        equations += groebner_linear(n, equations)
    if method == "implication":
        equations += implication_units(n, equations)
    basis = affine_basis(equations)
    if basis is None:
        return 0, 0, [0] * n
    free = n - len(basis)
    ones = (1 << (1 << free)) - 1
    valid = ones
    words = []
    independent = 0
    for q in range(n):
        key = 1 << q
        if key not in basis:
            word = variable_pattern(independent, free)
            independent += 1
        else:
            row = basis[key]
            word = ones if 0 in row else 0
            for monomial in row - {key, 0}:
                word ^= words[monomial.bit_length() - 1]
        words.append(word)
    for equation in equations:
        value = 0
        for monomial in equation:
            term = ones
            while monomial:
                wire = monomial & -monomial
                term &= words[wire.bit_length() - 1]
                monomial ^= wire
            value ^= term
        valid &= ~value
    return free, valid, words


def readout(valid, words, queries):
    population = valid.bit_count()
    results = []
    for y in queries:
        phase = 0
        while y:
            bit = y & -y
            phase ^= words[bit.bit_length() - 1]
            y ^= bit
        results.append(population - 2 * (phase & valid).bit_count())
    return results


def dense_reference(n, gates, outputs):
    """Integer statevector, storing H numerators exactly at each gate."""
    import numpy as np

    state = np.zeros(1 << (n + len(outputs)), dtype=np.int64)
    state[0] = 1

    def h(q):
        view = state.reshape(-1, 2, 1 << q)
        a, b = view[:, 0].copy(), view[:, 1].copy()
        view[:, 0] = a + b
        view[:, 1] = a - b

    for q in range(n):
        h(q)
    indices = np.arange(state.size)
    for *controls, target in gates:
        mask = sum(1 << q for q in controls)
        lo = indices[((indices & mask) == mask) & ((indices >> target & 1) == 0)]
        hi = lo | (1 << target)
        state[lo], state[hi] = state[hi], state[lo]
    for q in range(n):
        h(q)
    start = sum(b << (n + i) for i, b in enumerate(outputs))
    return state[start : start + (1 << n)].tolist()


def trajectory_reference(n, gates, outputs, queries):
    """Execute CX/CCX on concrete computational paths; sum the final H signs."""
    import numpy as np

    x = np.arange(1 << n, dtype=np.uint64)
    y = x.copy()
    for *controls, target in gates:
        mask = sum(1 << q for q in controls)
        y ^= ((y & mask) == mask).astype(np.uint64) << target
    x = x[(y >> n) == sum(bit << i for i, bit in enumerate(outputs))]
    return [
        len(x) - 2 * int((np.bitwise_count(x & query) & 1).sum()) for query in queries
    ]


def check_all_outputs():
    # Exhaust every output register of a three-data-wire instance, including
    # ancilla patterns that cannot occur and amplitudes canceled by final H.
    checked = 0
    for family in ("affine", "products", "implications", "mixed-quadratic"):
        gates, target = circuit(3, family)
        for output in product((0, 1), repeat=len(target)):
            coefficients = dense_reference(3, gates, output)
            for method in ("affine", "implication", "groebner"):
                _, valid, words = prepare(3, gates, output, method)
                assert readout(valid, words, range(8)) == coefficients
            checked += len(coefficients)
    return checked


def run(output, widths, repeats):
    families = ("affine", "products", "implications", "mixed-quadratic")
    with output.open("w", newline="") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(
            "data ancillas family readouts method free assignments solutions reference prep_ms batch_ms total_ms".split()
        )
        for n in widths:
            for family in families:
                gates, target = circuit(n, family)
                rng = random.Random(121)
                queries = (
                    list(range(1 << n))
                    if n <= 6
                    else [0, *rng.sample(range(1, 1 << n), 31)]
                )
                if n <= 6:
                    reference = dense_reference(n, gates, target)
                    oracle = "dense"
                else:
                    reference = trajectory_reference(n, gates, target, queries)
                    oracle = "paths"
                methods = ["affine", "implication", "groebner"]
                timings = {m: [] for m in methods}
                results = {}
                for trial in range(repeats):
                    order = methods[trial % 3 :] + methods[: trial % 3]
                    for method in order:
                        start = time.perf_counter_ns()
                        free, valid, words = prepare(n, gates, target, method)
                        ready = time.perf_counter_ns()
                        actual = readout(valid, words, queries)
                        end = time.perf_counter_ns()
                        assert actual == reference, (n, family, method)
                        timings[method].append(
                            [
                                (ready - start) / 1e6,
                                (end - ready) / 1e6,
                                (end - start) / 1e6,
                            ]
                        )
                        results[method] = (free, valid.bit_count())
                for method in methods:
                    free, count = results[method]
                    medians = [statistics.median(t) for t in zip(*timings[method])]
                    writer.writerow(
                        [
                            n,
                            len(target),
                            family,
                            len(queries),
                            method,
                            free,
                            1 << free,
                            count,
                            oracle,
                            *[f"{x:.5f}" for x in medians],
                        ]
                    )
                fp.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--widths", type=int, nargs="+", default=[6, 12, 18])
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if not all(3 <= n <= 18 and n % 3 == 0 for n in args.widths) or args.repeats < 1:
        parser.error(
            "widths must be multiples of three through 18 and repeats must be positive"
        )
    print(
        f"{check_all_outputs()} full-register amplitudes agree with dense at three data wires"
    )
    run(args.output, args.widths, args.repeats)
