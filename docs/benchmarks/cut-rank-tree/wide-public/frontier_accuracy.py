"""Audit exact graph-phase reference coefficients and their binary64 rounding."""

import argparse
import csv
import math
from fractions import Fraction
from pathlib import Path
import struct
import tempfile

from bench import linear_reference, normalized, run_one
from frontier_allowance import inputs
from grid_widths import grid_coefficients


def interval(integer, radical, divisor, bits):
    """Enclose (integer + radical * sqrt(2)) / divisor in rational endpoints."""
    scale = 1 << bits
    root = math.isqrt(2 * scale * scale)
    left = Fraction(integer * scale + radical * root, divisor * scale)
    right = Fraction(integer * scale + radical * (root + 1), divisor * scale)
    return min(left, right), max(left, right)


def certified(coeff, n):
    # The sum is a + b*w + c*w^2 + d*w^3, w = exp(i*pi/4), divided by 2^n.
    a, b, c, d = map(int, coeff)
    scale = 1 << n
    forms = [
        (2 * a, b - d, 2 * scale),
        (2 * c, b + d, 2 * scale),
        (a * a + b * b + c * c + d * d, a * (b - d) + c * (b + d), scale * scale),
    ]
    bits = 128
    while True:
        bounds = [interval(*form, bits) for form in forms]
        if all(float(lo).hex() == float(hi).hex() for lo, hi in bounds):
            return bounds
        bits *= 2


def upper_error(z, bound):
    z = Fraction.from_float(z)
    return max(abs(z - x) for x in bound)


def upper_float(value):
    rounded = float(value)
    return math.nextafter(rounded, math.inf) if rounded < value else rounded


def upper_root(value):
    rounded = math.sqrt(upper_float(value))
    return (
        math.nextafter(rounded, math.inf) if Fraction(rounded) ** 2 < value else rounded
    )


def ulp_distance(x, y):
    def ordered(z):
        word = int.from_bytes(struct.pack(">d", abs(z)), "big")
        return -word if z < 0 else word

    return abs(ordered(x) - ordered(y))


def rectangle(h, w, n, complement, extra=()):
    core = h * w
    edges = set(extra)
    for i in range(core):
        if i % h + 1 < h:
            edges.add((i, i + 1))
        if i + h < core:
            edges.add((i, i + h))
    return {
        (i, j) for j in range(core) for i in range(j) if ((i, j) in edges) != complement
    } | {(i, j) for i in range(core) for j in range(core, n)}


def rows_from(edges, n):
    rows = [0] * n
    for i, j in edges:
        rows[i] |= 1 << j
    return rows


def small_controls():
    # Direct phase histogram over every input and output. No transfer or FFT.
    n = 8
    zero_count = addresses = 0
    for complement in (False, True):
        for extra in ((), ((0, 5),)):
            edges = rectangle(2, 3, n, complement, extra)
            rows = rows_from(edges, n)
            for phases in ([0] * n, [1, 3, 5, 7, 1, 5, 3, 7]):
                exponents = [
                    sum(p for i, p in enumerate(phases) if x >> i & 1)
                    + 4 * sum((x >> i) & (x >> j) & 1 for i, j in edges)
                    for x in range(1 << n)
                ]
                min_mass = max_mass = Fraction(0)
                for y in range(1 << n):
                    hist = [0] * 8
                    for x, exponent in enumerate(exponents):
                        hist[(exponent + 4 * (x & y).bit_count()) % 8] += 1
                    coeff = tuple(hist[i] - hist[i + 4] for i in range(4))
                    assert coeff == linear_reference(rows, phases, [True] * n, y)
                    if not extra:
                        assert coeff == grid_coefficients(2, 3, phases, y, complement)
                    real, imag, prob = certified(coeff, n)
                    assert complex(float(real[0]), float(imag[0])) == normalized(
                        coeff, 2 * n
                    )
                    min_mass += prob[0]
                    max_mass += prob[1]
                    zero_count += not any(coeff)
                    addresses += 1
                assert min_mass <= 1 <= max_mass
    return addresses, zero_count


def read_logical_graph(n, gates):
    hadamards = [f"H {i}" for i in range(n)]
    assert gates[:n] == gates[-n:] == hadamards
    phase, edges = [0] * n, set()
    for gate in gates[n:-n]:
        name, *targets = gate.split()
        if name == "T":
            (q,) = targets
            phase[int(q)] += 1
        else:
            assert name == "CZ"
            pair = tuple(sorted(map(int, targets)))
            assert pair not in edges
            edges.add(pair)
    return phase, edges


def run(exe, output):
    small, zeros = small_controls()
    print(
        f"Exhaustive small controls: {small} addresses, {zeros} exact zeros", flush=True
    )
    with tempfile.TemporaryDirectory() as tmp, output.open("w", newline="") as out:
        g, q, dest = [Path(tmp) / s for s in ("gates", "queries", "amplitudes")]
        fields = "core seed graph order address_index amp_abs_error_bound amp_rel_error_bound probability prob_abs_error_bound prob_rel_error_bound max_component_ulps prob_ulps".split()
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(fields)
        for seed in (0, 137, 311):
            n = 160 if seed else 228
            for family in ("grid", "complement"):
                gates, addresses = inputs(seed, family, "logical")
                phase, edges = read_logical_graph(n, gates)
                if not seed:
                    assert edges == rectangle(14, 14, n, family == "complement")
                rows = rows_from(edges, n)
                bounds = {}
                for addr in dict.fromkeys(addresses):
                    if seed:
                        coeff = linear_reference(rows, phase, [True] * n, addr)
                    else:
                        coeff = grid_coefficients(
                            14, 14, phase, addr, family == "complement"
                        )
                    bounds[addr] = re, im, _ = certified(coeff, n)
                    assert normalized(coeff, 2 * n) == complex(
                        float(re[0]), float(im[0])
                    )
                for order in ("logical", "shuffled"):
                    gates, physical = inputs(seed, family, order)
                    g.write_text("\n".join(gates))
                    q.write_text("\n".join(map(str, physical)))
                    status, route, _, _, _, raw = run_one(exe, n, g, q, dest)
                    assert (status, route) == ("ok", "CutRankTree")
                    for i, (addr, (x, y)) in enumerate(
                        zip(addresses, struct.iter_unpack("<dd", raw), strict=True)
                    ):
                        re, im, prob = bounds[addr]
                        p = x * x + y * y
                        sq_err = upper_error(x, re) ** 2 + upper_error(y, im) ** 2
                        p_err = upper_error(p, prob)
                        # The wide fixtures have strictly positive Born probabilities.
                        assert prob[0] > 0
                        writer.writerow(
                            [
                                "6x10+16" if seed else "14x14",
                                seed or "",
                                family,
                                order,
                                i,
                                upper_root(sq_err),
                                upper_root(sq_err / prob[0]),
                                float(prob[0]),
                                upper_float(p_err),
                                upper_float(p_err / prob[0]),
                                max(
                                    ulp_distance(x, float(re[0])),
                                    ulp_distance(y, float(im[0])),
                                ),
                                ulp_distance(p, float(prob[0])),
                            ]
                        )
                out.flush()
                print(f"Certified {seed} {family}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("worker", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.worker.resolve(), args.output)
