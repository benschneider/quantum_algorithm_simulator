"""Test how extra long-range CZ couplings change guarded indexed grid readout."""

import argparse
import csv
import hashlib
import math
from pathlib import Path
import random
import struct
import tempfile

from bench import linear_reference, normalized, run_one
from frontier_trials import core_edges, wider

N = 160
HEIGHT = 6
CORE = 60
COUNTS = (0, 1, 2, 4, 8, 16, 24)
SEEDS = (137, 311)


def couplings(seed):
    # Manhattan distance at least six in the logical 6 x 10 lattice.
    candidates = [
        (i, j)
        for j in range(CORE)
        for i in range(j)
        if abs(j // HEIGHT - i // HEIGHT) + abs(j % HEIGHT - i % HEIGHT) >= 6
    ]
    random.Random(seed).shuffle(candidates)
    return candidates


def cut_cost(rows):
    """Bound the number of distinct sign keys the logical-order oracle can hold."""
    work = 0
    peak = 1
    for i in range(len(rows)):
        future = ~((1 << i) - 1)
        pivots = {}
        for row in rows[:i]:
            col = row & future
            while col:
                pivot = col.bit_length() - 1
                if pivot not in pivots:
                    pivots[pivot] = col
                    break
                col ^= pivots[pivot]
        size = 1 << len(pivots)
        work += size
        peak = max(peak, size)
    return peak, work


def greedy_width(changes, order):
    """Replay the core's greedy ordering to diagnose relabeling-dependent declines."""
    wires = list(range(N))
    if order == "shuffled":
        random.Random(7031).shuffle(wires)
    neighbors = [set() for _ in range(CORE)]
    for i, j in core_edges("grid6", CORE) + changes:
        neighbors[i].add(j)
        neighbors[j].add(i)
    remaining = set(range(CORE))
    boundary = set()
    candidates = {min(remaining, key=lambda q: (len(neighbors[q]), wires[q]))}
    peak = 0
    while remaining:

        def cost(q):
            closed = sum(neighbors[r] & remaining == {q} for r in boundary)
            degree = len(neighbors[q] & remaining)
            return len(boundary) - closed + bool(degree), degree, wires[q]

        q = min(candidates, key=cost)
        remaining.remove(q)
        candidates.remove(q)
        candidates.update(neighbors[q] & remaining)
        boundary.add(q)
        boundary = {r for r in boundary if neighbors[r] & remaining}
        peak = max(peak, len(boundary))
    return peak


def fixture(family, changes, order):
    kind = "grid6" if family == "grid" else "complement-grid6"
    gates, addresses, _ = wider(N, kind, CORE, order, reference=False)
    wires = [int(g.split()[1]) for g in gates[:N]]
    pairs = [f"CZ {wires[i]} {wires[j]}" for i, j in changes]
    if family == "grid":
        offset = next(i for i, g in enumerate(gates) if g.startswith("T "))
        gates[offset:offset] = pairs
    else:
        removed = set(pairs)
        original = len(gates)
        gates = [g for g in gates if g not in removed]
        assert original - len(gates) == len(removed)
    return gates, addresses


def logical_rows(family, changes):
    edges = set(core_edges("grid6", CORE)) | set(changes)
    rows = [0] * N
    for i in range(CORE):
        for j in range(i + 1, CORE):
            if ((i, j) in edges) == (family == "grid"):
                rows[i] |= 1 << j
        rows[i] |= ((1 << N) - 1) ^ ((1 << CORE) - 1)
    return rows


def reference(rows, logical):
    rng = random.Random(9084 + CORE)
    phases = [rng.choice((1, 3, 5, 7)) for _ in range(N)]
    free = [True] * N
    return {
        y: normalized(linear_reference(rows, phases, free, y), 2 * N)
        for y in set(logical)
    }


def run(exe, output, repeats):
    if repeats < 1:
        raise ValueError("repeats must be positive")
    with tempfile.TemporaryDirectory() as tmp, output.open("w", newline="") as f:
        gates_file, queries_file, dest = [Path(tmp) / s for s in ("g", "q", "out")]
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "family added_core_CZ seed order gates trial status route api_ms peak_MiB greedy_core_width logical_oracle_rank logical_oracle_work max_rel_error digest".split()
        )
        for count in COUNTS:
            for seed in SEEDS[:1] if count == 0 else SEEDS:
                changes = couplings(seed)[:count]
                for family in ("grid", "complement"):
                    logical = fixture(family, changes, "logical")[1]
                    ref = None
                    rows = logical_rows(family, changes)
                    peak, work = cut_cost(rows)
                    expected_digest = None
                    for order in ("logical", "shuffled"):
                        core_width = greedy_width(changes, order)
                        gates, addresses = fixture(family, changes, order)
                        gates_file.write_text("\n".join(gates))
                        queries_file.write_text("\n".join(map(str, addresses)))
                        for trial in range(1, repeats + 1):
                            status, route, ms, _, rss, raw = run_one(
                                exe, N, gates_file, queries_file, dest
                            )
                            digest = error = ""
                            if raw is not None:
                                if ref is None:
                                    if peak > (1 << 16) or work > 1_000_000:
                                        raise RuntimeError(
                                            "admitted fixture exceeds reference budget"
                                        )
                                    ref = reference(rows, logical)
                                vals = [
                                    complex(*v) for v in struct.iter_unpack("<dd", raw)
                                ]
                                assert len(vals) == len(logical) and vals[1] == vals[-1]
                                errors = []
                                for y, z in zip(logical, vals):
                                    diff = abs(z - ref[y])
                                    assert diff <= max(
                                        1e-12 * abs(ref[y]), 4 * math.ulp(abs(ref[y]))
                                    )
                                    errors.append(
                                        diff / abs(ref[y]) if ref[y] else diff
                                    )
                                error = max(errors)
                                digest = hashlib.sha256(raw).hexdigest()
                                if expected_digest is None:
                                    expected_digest = digest
                                assert digest == expected_digest
                            writer.writerow(
                                [
                                    family,
                                    count,
                                    seed if count else "",
                                    order,
                                    len(gates),
                                    trial,
                                    status,
                                    route,
                                    ms,
                                    rss,
                                    core_width,
                                    peak.bit_length() - 1,
                                    work,
                                    error,
                                    digest,
                                ]
                            )
                        f.flush()
                        print(family, count, seed, order, status, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("worker", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--repeats", default=3, type=int)
    args = p.parse_args()
    run(args.worker.resolve(), args.output.resolve(), args.repeats)
