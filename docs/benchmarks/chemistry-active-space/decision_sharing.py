"""Exact branch sharing of the real continuous-angle paired trial states."""

import argparse
import csv
from fractions import Fraction
from pathlib import Path

import numpy as np


def diagram(terms, width):
    # The zero vector has scale zero. Node zero represents the constant one.
    nodes = [None]
    intern = {}

    def build(items, bit):
        if not items:
            return 0, 0
        if bit < 0:
            assert len(items) == 1
            return items[0][1], 0
        halves = ([], [])
        for address, value in items:
            halves[(address >> bit) & 1].append((address, value))
        a, left = build(halves[0], bit - 1)
        b, right = build(halves[1], bit - 1)
        if a == b and left == right:
            return a, left
        scale = a or b
        key = (bit, a / scale, left, b / scale, right)
        if key not in intern:
            intern[key] = len(nodes)
            nodes.append(key)
        return scale, intern[key]

    root_scale, root = build(sorted(terms.items()), width - 1)
    decoded = {}

    def visit(node, factor, bit, prefix):
        if factor == 0:
            return
        if bit < 0:
            assert node == 0
            decoded[prefix] = factor
            return
        child = nodes[node]
        if child is None or bit > child[0]:
            visit(node, factor, bit - 1, prefix)
            visit(node, factor, bit - 1, prefix | (1 << bit))
        else:
            level, a, left, b, right = child
            assert bit == level
            visit(left, factor * a, bit - 1, prefix)
            visit(right, factor * b, bit - 1, prefix | (1 << bit))

    visit(root, root_scale, width - 1, 0)
    assert decoded == terms
    weights = {w for _, a, _, b, _ in intern for w in (a, b) if abs(w) not in (0, 1)}
    return len(nodes) - 1, len(weights)


def measure(path):
    n = int(path.name.split("-")[0][1:])
    with np.load(path) as fixture:
        assert str(fixture["seed_kind"]) == "optimized_paired_circuit"
        assert abs(np.linalg.norm(fixture["amplitudes"]) - 1.0) < 1e-12
        coeffs = {
            int(mask): Fraction(float(z))
            for mask, z in zip(fixture["masks"], fixture["amplitudes"], strict=True)
            if z != 0
        }
    for dataset in ("circuit", "equal-weight control"):
        weights = coeffs if dataset == "circuit" else dict.fromkeys(coeffs, Fraction(1))
        encodings = {
            "pair qubits": (n, weights),
            "spin blocked": (2 * n, {m | (m << n): z for m, z in weights.items()}),
            "spin interleaved": (
                2 * n,
                {
                    sum(3 << (2 * i) for i in range(n) if (m >> i) & 1): z
                    for m, z in weights.items()
                },
            ),
        }
        for name, (width, terms) in encodings.items():
            count, nonunit = diagram(terms, width)
            yield (
                path.stem,
                dataset,
                name,
                width,
                len(terms),
                len({abs(z) for z in terms.values()}),
                count,
                nonunit,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixtures", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with args.output.open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            "case dataset encoding wires support distinct_magnitudes nodes distinct_nonunit_edge_weights".split()
        )
        for fixture in args.fixtures:
            out.writerows(measure(fixture))
