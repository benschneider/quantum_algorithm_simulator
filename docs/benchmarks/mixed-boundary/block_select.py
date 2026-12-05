"""Experimental local-block selector for mixed-fixture basis-amplitude queries."""
import heapq
from functools import cache
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from bulk_handoff import measure
from shared_tensor import compile_tree, evaluate, network


def local_tree(nodes, seed, batch_bits):
    """Only rescore neighbors of the subtree that was just merged."""
    rng = random.Random(seed)
    penalty = seed % 3
    legs = [sum(1 << edge for edge in axes) for axes, _, _ in nodes]
    masks = [mask for _, mask, _ in nodes]
    neighbors = {i: set() for i in range(len(nodes))}
    queue = []

    def connect(i, j):
        a, b = legs[i], legs[j]
        keys = min(batch_bits, (masks[i] | masks[j]).bit_count())
        score = 2 * (a ^ b).bit_count() + penalty * keys
        heapq.heappush(queue, (score, (a | b).bit_count(), rng.random(), i, j))
        neighbors[i].add(j)
        neighbors[j].add(i)

    owners = {}
    for j, (axes, _, _) in enumerate(nodes):
        for edge in axes:
            if edge in owners:
                i = owners.pop(edge)
                if i not in neighbors[j]:
                    connect(i, j)
            else:
                owners[edge] = j
    steps = []
    while len(neighbors) > 1:
        while queue:
            _, _, _, i, j = heapq.heappop(queue)
            if i in neighbors and j in neighbors:
                break
        else:
            # Each disconnected component has already contracted to a scalar.
            i, j = list(neighbors)[:2]
        adjacent = (neighbors.pop(i) | neighbors.pop(j)) - {i, j}
        k = len(legs)
        neighbors[k] = set()
        legs.append(legs[i] ^ legs[j])
        masks.append(masks[i] | masks[j])
        for other in sorted(adjacent):
            neighbors[other].difference_update((i, j))
            connect(other, k)
        steps.append((i, j))
    return steps


def contraction_ns(elements, macs):
    return 4800 + 2 * elements + 0.015 * macs


def dense_estimate_ms(n, tail_gates):
    return (1 << n) * (3 + 1.15 * tail_gates) / 1e6


def select_plan(nodes, addresses, *, include_visits=False):
    unique = set(addresses)
    first = addresses[0]
    varying = 0
    for addr in unique:
        varying |= first ^ addr
    cube = len(unique) == 1 << varying.bit_count()

    @cache
    def projections(mask):
        if cube:
            return 1 << (mask & varying).bit_count()
        return len({addr & mask for addr in unique})

    best = None
    # Fixed before validation. Coefficients approximate single-worker costs
    # on the benchmark host using the earlier shared-trials.csv stage timings.
    for seed in range(12):
        moves = local_tree(nodes, seed, (len(addresses) - 1).bit_length())
        compiled, ranks, calls = compile_tree(nodes, moves, len(addresses), projections, 32 << 20)
        score_ns = 0
        for idx, ((i, j, _, macs), visits) in enumerate(zip(compiled[0], calls), len(nodes)):
            elements = (1 << ranks[i]) + (1 << ranks[j]) + (1 << ranks[idx])
            score_ns += visits * contraction_ns(elements, macs)
        if best is None or score_ns < best[0]:
            best = score_ns, max(ranks), compiled
            best_ranks, best_calls = ranks, calls
    if include_visits:
        return (*best, best_ranks, best_calls)
    return best


def source_queries(native, n, gates_file, addresses_file, ops, queries):
    """Use Quantsim's terminal permutation plan before costing either route."""
    result = subprocess.run(
        [str(native), str(n), str(gates_file), str(len(ops)), "remap", str(addresses_file)],
        check=True, capture_output=True, text=True,
    )
    depth, *mapped = map(int, result.stdout.splitlines())
    if not 0 <= depth <= len(ops) or len(mapped) != len(queries):
        raise ValueError("invalid native remap result")
    return ops[:depth], mapped


def main():
    _, width, gates_file, addresses_file, out, mode, native, prefix = sys.argv
    n, depth = int(width), int(prefix)
    ops = Path(gates_file).read_text().splitlines()
    addresses = list(map(int, Path(addresses_file).read_text().splitlines()))
    if mode not in ("auto", "affine", "blocks", "auto-authored", "blocks-authored") or not addresses:
        raise ValueError("invalid solver mode or empty address batch")
    start = time.perf_counter()
    route = mode.removesuffix("-authored")
    full_depth = len(ops)
    if mode in ("auto", "blocks"):
        ops, addresses = source_queries(native, n, gates_file, addresses_file, ops, addresses)
    # If the permutation includes part of the specified affine preparation,
    # the native dense path must start at the beginning of this shorter circuit.
    dense_method = "affine" if 0 < depth <= len(ops) else "dense"
    dense_ms = dense_estimate_ms(n, len(ops) - (depth if dense_method == "affine" else 0))
    block_ms = bits = 0
    if route != "affine":
        nodes = network(n, ops)
        score, bits, compiled = select_plan(nodes, addresses)
        block_ms = score / 1e6
        if route == "auto":
            route = "blocks" if block_ms <= dense_ms else dense_method
    decided = time.perf_counter()
    child_rss = 0
    if route == "blocks":
        values, _, _, _ = evaluate(nodes, addresses, compiled, True)
    elif len(ops) == full_depth:
        _, _, _, child_rss = measure([native, n, gates_file, depth, route, addresses_file, out])
    else:
        # The native worker reads a circuit and ordered queries from files.
        with tempfile.TemporaryDirectory() as tmp:
            gates = Path(tmp) / "prefix"
            queries = Path(tmp) / "queries"
            gates.write_text("\n".join(ops))
            queries.write_text("\n".join(map(str, addresses)))
            _, _, _, child_rss = measure([native, n, gates, min(depth, len(ops)), route, queries, out])
    end = time.perf_counter()
    if route == "blocks":
        values.tofile(out)
    print(f"{route},{(end-start)*1000:.6f},{(decided-start)*1000:.6f},"
          f"{(end-decided)*1000:.6f},{bits},{block_ms:.6f},{dense_ms:.6f},{child_rss}")


if __name__ == "__main__":
    main()
