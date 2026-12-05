"""Check the eight-round chain via a spatial contraction of the circuit itself.

Each controlled gate is |0><0| x I + |1><1| x X (or Z). Give each gate its
own summation bit on the bond it crosses. At each wire, multiply its local
operators in time order, separately for every choice of neighboring bond bits.
This gives an untruncated state tensor and its local analytic Ry derivatives.
No simulator state, canonical decomposition or observable cone is used.
"""

import argparse
import csv
import math
from pathlib import Path

import mpmath as mp
import numpy as np

from mixed_gradient_reference import reference
from wide_gradient_sweep import fixture

IDENTITY = np.eye(2, dtype=complex)
H = math.sqrt(0.5) * np.array([[1, 1], [1, -1]])
PAULIS = {
    "X": np.array([[0, 1], [1, 0]]),
    "Y": np.array([[0, -1j], [1j, 0]]),
    "Z": np.diag([1, -1]),
}


def chain_wires(f):
    neighbors = [set() for _ in range(f.n)]
    for name, *args in f.gates:
        if name in ("cx", "cz"):
            a, b = args
            neighbors[a].add(b)
            neighbors[b].add(a)
    ends = [q for q, adj in enumerate(neighbors) if len(adj) == 1]
    assert len(ends) == 2
    chain = [min(ends)]
    while chain[-1] != max(ends):
        (q,) = neighbors[chain[-1]].difference(chain[-2:])
        chain.append(q)
    assert len(set(chain)) == f.n
    return chain


def local_tensors(f, point, positions):
    events = [[] for _ in range(f.n)]
    counts = [0] * (f.n + 1)
    slot = 0
    for name, q, *args in f.gates:
        p = positions[q]
        if name in ("cx", "cz"):
            other = positions[args[0]]
            bond = max(p, other)
            assert abs(p - other) == 1
            for site, action in [(p, "project"), (other, name)]:
                events[site].append((action, bond, counts[bond]))
            counts[bond] += 1
        elif name == "ry":
            events[p].append((name, slot))
            slot += 1
        else:
            events[p].append((name, *args))
    assert slot == len(point)
    tensors = []
    for p, ops in enumerate(events):
        slots = [op[1] for op in ops if op[0] == "ry"]
        left, right = 1 << counts[p], 1 << counts[p + 1]
        # Block 0 is the ket. The remaining blocks are its local derivatives.
        a = np.zeros((1 + len(slots), 2, left, right), complex)
        a[0, 0] = 1
        for name, *args in ops:
            if name in ("project", "cx", "cz"):
                bond, bit = args
                labels = np.arange(left)[:, None] if bond == p else np.arange(right)
                active = (labels & (1 << bit)) != 0
                if name == "project":
                    a[:, 0] *= ~active
                    a[:, 1] *= active
                elif name == "cx":
                    a = np.where(active, a[:, ::-1], a)
                else:
                    a[:, 1] *= np.where(active, -1, 1)
                continue
            if name == "ry":
                angle = point[args[0]] / 2
                s, c = math.sin(angle), math.cos(angle)
                u = np.array([[c, -s], [s, c]])
            elif name == "phase":
                u = np.diag([1, np.exp(1j * args[0])])
            elif name == "s":
                u = np.diag([1, 1j])
            elif name == "h":
                u = H
            else:
                raise ValueError(name)
            a = np.einsum("ij,vjlr->vilr", u, a)
            if name == "ry":
                # dRy/dtheta = (-iY/2) Ry; this slot occurs once in the circuit.
                i = slots.index(args[0]) + 1
                a[i, 0], a[i, 1] = -0.5 * a[0, 1], 0.5 * a[0, 0]
        tensors.append((slots, a))
    return tensors, 1 << max(counts)


def observable_transitions(f, positions):
    # Paths start in 0 and end in 1 after inserting exactly one term. State 2
    # holds the first half of a two-site term across its single physical bond.
    ops = [[(0, 0, IDENTITY), (1, 1, IDENTITY)] for _ in positions]
    for weight, factors in f.terms:
        terms = sorted((positions[q], PAULIS[p]) for q, p in factors)
        p, op = terms[0]
        if len(terms) == 1:
            ops[p].append((0, 1, weight * op))
        else:
            assert len(terms) == 2 and terms[1][0] == p + 1
            assert all(t[1] != 2 for t in ops[p])  # one pair per bond in this fixture
            ops[p].append((0, 2, weight * op))
            ops[p + 1].append((2, 1, terms[1][1]))
    return ops


def contract(f, point):
    positions = {q: i for i, q in enumerate(chain_wires(f))}
    tensors, max_bond = local_tensors(f, point, positions)
    transitions = observable_transitions(f, positions)
    left = [np.array([1.0, 0.0, 0.0], complex).reshape(3, 1, 1)]
    for (_, blocks), ops in zip(tensors, transitions, strict=True):
        a = blocks[0]
        acc = np.zeros((3, a.shape[-1], a.shape[-1]), complex)
        for src, dst, op in ops:
            for i, j in zip(*op.nonzero()):
                acc[dst] += op[i, j] * (a[i].conj().T @ left[-1][src] @ a[j])
        left.append(acc)
    norm = left[-1][0, 0, 0]
    assert abs(norm - 1) < 1e-12
    energy = left[-1][1, 0, 0] / norm.real
    assert abs(energy.imag) < 1e-12
    # Differentiate <H>/<I> to remove cumulative floating-point norm drift.
    # State 0 is the identity prefix and state 1 has completed the observable.
    for prefix in left:
        prefix[1] -= energy.real * prefix[0]
    right = np.array([0.0, 1.0, 0.0], complex).reshape(3, 1, 1)
    grad = np.zeros(len(point))
    for p in reversed(range(f.n)):
        slots, blocks = tensors[p]
        a = blocks[0]
        dual = np.zeros_like(a)
        acc = np.zeros((3, a.shape[1], a.shape[1]), complex)
        for src, dst, op in transitions[p]:
            for i, j in zip(*op.nonzero()):
                partial = op[i, j] * (a[j] @ right[dst])
                acc[src] += partial @ a[i].conj().T
                dual[i] += left[p][src] @ partial
        for k, da in zip(slots, blocks[1:], strict=True):
            grad[k] = 2 * np.vdot(da, dual).real / norm.real
        right = acc
    return np.r_[f.constant + energy.real, grad], max_bond


def compare(f, binding, actual, expected, method, max_bond):
    with mp.workdps(75):
        errors = [abs(mp.mpf(a) - e) for a, e in zip(actual, expected, strict=True)]
        assert len(errors) == len(f.points[binding]) + 1
        assert all(mp.isfinite(e) for e in errors)
        e, g = errors[0], max(errors[1:])
        assert max(e, g) < mp.mpf("5e-12"), (f.name, binding, e, g)
        return dict(
            circuit=f.name,
            binding=binding,
            comparison=method,
            max_bond=max_bond,
            terms=len(f.terms),
            gradients=len(errors) - 1,
            reference_energy=mp.nstr(mp.mpf(expected[0]), 17),
            energy_error=mp.nstr(e, 12),
            max_gradient_error=mp.nstr(g, 12),
            worst_slot=errors[1:].index(g),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "vectors", type=Path, help="output oracle rows, energy then all gradients"
    )
    parser.add_argument(
        "--observed", type=Path, help="two numeric rows from the target implementation"
    )
    parser.add_argument(
        "--checks", type=Path, help="write per-binding comparison results"
    )
    args = parser.parse_args()
    checks = []
    small = fixture(8, 8, False)
    for i, point in enumerate(small.points):
        row, bond = contract(small, point)
        expected = reference(
            small.n, small.gates, small.terms, point, small.constant, full=True
        )
        checks.append(
            compare(small, i, row, expected, "spatial-vs-dense-60digit", bond)
        )
    f = fixture(128, 8, False)
    results = [contract(f, point) for point in f.points]
    np.savetxt(args.vectors, [r for r, _ in results], fmt="%.17g")
    if args.observed:
        for i, (row, (expected, bond)) in enumerate(
            zip(np.loadtxt(args.observed), results, strict=True)
        ):
            checks.append(
                compare(f, i, row, expected, "observed-vs-spatial-complex128", bond)
            )
    for row in checks:
        print(row)
    if args.checks:
        with args.checks.open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=checks[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(checks)


if __name__ == "__main__":
    main()
