"""Benchmark an exact tensor contraction tree for a batch of basis amplitudes."""
import itertools
import math
import random
import sys
import time
from pathlib import Path

from run import THREADS  # Install the benchmark's thread settings before loading NumPy.
import numpy as np

# Heuristic in multiply-accumulate units, accounting for the fixed overhead
# of dispatching even a tiny NumPy contraction. Used only for ordering plans.
CONTRACTION_OVERHEAD = 128


def network(n, ops):
    """Fold single-wire gates into the next pair tensor or the final measurement bra."""
    edges = itertools.count()
    legs = [None] * n
    zero = np.array([[1.0], [0.0]], dtype=complex)
    identity = np.eye(2, dtype=complex)
    pending = [zero] * n
    h = np.array([[1, 1], [1, -1]]) / math.sqrt(2)
    t = np.diag([1, np.exp(1j * math.pi / 4)])
    cx = np.eye(4)[[0, 1, 3, 2]]
    nodes = []
    for line in ops:
        name, wire, *args = line.split()
        q = int(wire)
        if name == "SWAP":
            r = int(args[0])
            legs[q], legs[r] = legs[r], legs[q]
            pending[q], pending[r] = pending[r], pending[q]
            continue
        if name in ("CX", "CNOT"):
            r = int(args[0])
            before = tuple(e for e in (legs[q], legs[r]) if e is not None)
            legs[q], legs[r] = next(edges), next(edges)
            axes = (legs[q], legs[r], *before)
            value = cx @ np.kron(pending[q], pending[r])
            nodes.append((axes, 0, value.reshape((2,) * len(axes))))
            pending[q] = pending[r] = identity
            continue
        if name == "X":
            gate = np.array([[0, 1], [1, 0]])
        elif name in ("H", "T"):
            gate = h if name == "H" else t
        elif name in ("Ry", "Rz"):
            a = float(np.float32(args[0])) / 2
            if name == "Ry":
                gate = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
            else:
                gate = np.diag(np.exp(1j * np.array([-a, a])))
        else:
            raise ValueError(f"Unsupported benchmark gate {name}")
        pending[q] = gate @ pending[q]
    for q, (leg, gate) in enumerate(zip(legs, pending)):
        axes = () if leg is None else (leg,)
        nodes.append((axes, 1 << q, gate.reshape((2,) + (2,) * len(axes))))
    return nodes


def tree(nodes, seed, batch_bits):
    rng = random.Random(seed)
    active = {i: (set(legs), mask) for i, (legs, mask, _) in enumerate(nodes)}
    steps = []
    # Vary the penalty for joining subtrees that depend on more requested bits.
    penalty = (0, 0.5, 1)[seed % 3]
    while len(active) > 1:
        owners, neighbors = {}, set()
        for j, (legs, _) in active.items():
            for leg in legs:
                if leg in owners:
                    neighbors.add((owners[leg], j))
                else:
                    owners[leg] = j
        if not neighbors:  # Independent scalar components.
            neighbors.add(tuple(list(active)[:2]))

        def priority(pair):
            i, j = pair
            a, x = active[i]
            b, y = active[j]
            rank = len(a ^ b)
            keys = min(batch_bits, (x | y).bit_count())
            return rank + penalty * keys, len(a | b), rng.random()

        i, j = min(sorted(neighbors), key=priority)
        a, x = active.pop(i)
        b, y = active.pop(j)
        active[len(nodes) + len(steps)] = (a ^ b, x | y)
        steps.append((i, j))
    return steps


def compile_tree(nodes, steps, count, key_count, cache_limit):
    axes = [a for a, _, _ in nodes]
    masks = [m for _, m, _ in nodes]
    program = []
    candidates = []
    for i, j in steps:
        a, b = axes[i], axes[j]
        common = [v for v in a if v in b]
        out = tuple(v for v in a + b if v not in common)
        axes.append(out)
        mask = masks[i] | masks[j]
        masks.append(mask)
        keys = key_count(mask)
        ops = 1 << (len(out) + len(common))
        program.append((i, j, ([a.index(v) for v in common], [b.index(v) for v in common]), ops))
        size = (16 << len(out)) * keys
        if keys < count and size <= cache_limit:
            saved_work = (count - keys) * (CONTRACTION_OVERHEAD + ops)
            candidates.append((saved_work / size, len(axes) - 1, size))
    cached = set()
    used = 0
    for _, idx, size in sorted(candidates, reverse=True):
        if size <= cache_limit - used:
            cached.add(idx)
            used += size
    # A memoized parent calls each child once per distinct parent key.
    calls = [0] * len(masks)
    calls[-1] = count

    for offset in reversed(range(len(program))):
        idx = len(nodes) + offset
        i, j, _, ops = program[offset]
        visits = key_count(masks[idx]) if idx in cached else calls[idx]
        calls[i] = calls[j] = visits

    visits = [calls[i] if i not in cached else key_count(masks[i])
              for i in range(len(nodes), len(masks))]
    return (program, masks, cached), list(map(len, axes)), visits


def plan(nodes, addresses, cache_limit=32 << 20):
    keys_per_mask = {}

    def key_count(mask):
        if mask not in keys_per_mask:
            keys_per_mask[mask] = len({addr & mask for addr in addresses})
        return keys_per_mask[mask]

    count = len(addresses)
    best = None
    for seed in range(24):
        steps = tree(nodes, seed, (count - 1).bit_length())
        compiled, _, visits = compile_tree(nodes, steps, count, key_count, cache_limit)
        work = sum(calls * (CONTRACTION_OVERHEAD + op[-1])
                   for calls, op in zip(visits, compiled[0]))
        if best is None or work < best[0]:
            best = work, compiled
    return best[1]


def evaluate(nodes, addresses, compiled, shared, *, memo=None):
    program, masks, cached = compiled
    if memo is None:
        memo = {i: {} for i in cached} if shared else {}
    contractions = hits = retained = 0

    def visit(i, address):
        nonlocal contractions, hits, retained
        key = address & masks[i]
        if i < len(nodes):
            tensor = nodes[i][2]
            return tensor[int(bool(key))] if masks[i] else tensor
        cache = memo.get(i)
        if cache is not None and key in cache:
            hits += 1
            return cache[key]
        left, right, axes, _ = program[i - len(nodes)]
        value = np.tensordot(visit(left, address), visit(right, address), axes)
        contractions += 1
        if cache is not None:
            cache[key] = value
            retained += value.nbytes
        return value

    amplitudes = np.asarray([visit(len(masks) - 1, addr) for addr in addresses], dtype="<c16")
    return amplitudes, contractions, hits, retained


if __name__ == "__main__":
    _, n, gates_path, addresses_path, outfile, mode = sys.argv
    ops = Path(gates_path).read_text().splitlines()
    addresses = list(map(int, Path(addresses_path).read_text().splitlines()))
    if mode not in ("shared", "independent") or not addresses:
        raise ValueError("Expected a nonempty query batch and shared or independent mode")
    start = time.perf_counter()
    nodes = network(int(n), ops)
    compiled = plan(nodes, addresses)
    ready = time.perf_counter()
    amps, contractions, hits, retained = evaluate(nodes, addresses, compiled, mode == "shared")
    end = time.perf_counter()
    amps.tofile(outfile)
    print(f"{(end-start)*1000:.6f},{(ready-start)*1000:.6f},{(end-ready)*1000:.6f},"
          f"{contractions},{hits},{retained/2**20:.6f}")
