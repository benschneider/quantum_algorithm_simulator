"""Time reusable contractions when the static block and dense estimates are close."""
import statistics
import sys
import time
from pathlib import Path

from block_select import contraction_ns, dense_estimate_ms, select_plan
from bulk_handoff import measure
from shared_tensor import evaluate, network
import numpy as np


class ProbeDeadline(Exception):
    """Stop between contractions; any completed cache entries remain valid."""


def reachable_work(program, unit_ns, visits, leaves, budget_ns):
    """Predict the model weight reachable on the first address before the time limit."""
    stack = [(leaves + len(program) - 1, False)]
    spent = weight = 0
    while stack:
        idx, ready = stack.pop()
        if idx < leaves:
            continue
        k = idx - leaves
        if not ready:
            a, b, _, _ = program[k]
            stack.extend(((idx, True), (b, False), (a, False)))
            continue
        cost = unit_ns[k]
        if cost > min(budget_ns / 4, (budget_ns - spent) / 2):
            break
        spent += cost
        weight += visits[k] * cost
    return weight


def pilot(nodes, addresses, compiled, ranks, visits, block_ms, dense_ms, *, guarded=False):
    start = time.perf_counter_ns()
    budget_ns = min(20e6, 0.025 * min(block_ms, dense_ms) * 1e6)
    deadline = start + budget_ns
    program, masks, cached = compiled
    memo = {i: {} for i in cached}
    unit_ns = []
    for k, (left, right, _, macs) in enumerate(program, len(nodes)):
        elements = (1 << ranks[k]) + (1 << ranks[left]) + (1 << ranks[right])
        unit_ns.append(contraction_ns(elements, macs))
    route = "blocks" if block_ms <= dense_ms else "affine"
    if guarded:
        weight = reachable_work(program, unit_ns, visits, len(nodes), budget_ns)
        if weight < 0.5 * block_ms * 1e6:
            return route, block_ms, None, [], 0, 0
    samples = [[] for _ in program]
    first_internal = len(nodes)

    def visit(i, addr):
        key = addr & masks[i]
        if i < first_internal:
            value = nodes[i][2]
            return value[int(bool(key))] if masks[i] else value
        cache = memo.get(i)
        if cache is not None and key in cache:
            return cache[key]
        k = i - first_internal
        left, right, axes, _ = program[k]
        a, b = visit(left, addr), visit(right, addr)
        tick = time.perf_counter_ns()
        expected = samples[k][-1] if samples[k] else unit_ns[k]
        remaining = deadline - tick
        allowance = min(budget_ns / 4, remaining / 2) if guarded else remaining
        if expected > allowance:
            raise ProbeDeadline
        result = np.tensordot(a, b, axes)
        samples[k].append(time.perf_counter_ns() - tick)
        if cache is not None:
            cache[key] = result
        return result

    prefix = []
    completed_ns = 0
    try:
        for addr in addresses[:8]:
            prefix.append(visit(len(masks) - 1, addr))
            completed_ns = time.perf_counter_ns() - start
    except ProbeDeadline:
        pass

    revised_ns = observed_weight = 0
    for prior, timings, count in zip(unit_ns, samples, visits):
        cost = prior
        if timings:
            observed_weight += prior * count
            if len(timings) > 1:
                # Repeated visits benefit from warm buffers. Amortize the cold first use.
                warm = statistics.median(timings[1:])
                cost = (timings[0] + (count - 1) * warm) / count
            elif count == 1:
                cost = timings[0]
            else:
                cost = (prior + timings[0]) / 2
        revised_ns += count * cost
    # Credit only finished answers. Cached subtrees from a partial answer also survive.
    remaining_ms = max(0, revised_ns - completed_ns) / 1e6
    coverage = observed_weight / (block_ms * 1e6)
    if coverage >= 0.5:
        if remaining_ms < 0.95 * dense_ms:
            route = "blocks"
        elif remaining_ms > 1.05 * dense_ms:
            route = "affine"
    return route, remaining_ms, memo, prefix, sum(map(len, samples)), coverage


def main():
    _, width, gates_file, addr_file, out, mode, native, prefix_depth = sys.argv
    if mode not in ("probe", "guarded"):
        raise ValueError("expected probe or guarded mode")
    n, depth = int(width), int(prefix_depth)
    ops = Path(gates_file).read_text().splitlines()
    addresses = list(map(int, Path(addr_file).read_text().splitlines()))
    dense_ms = dense_estimate_ms(n, len(ops) - depth)
    start = time.perf_counter()
    nodes = network(n, ops)
    score, bits, compiled, ranks, visits = select_plan(nodes, addresses, include_visits=True)
    block_ms = updated_ms = score / 1e6
    route = "blocks" if block_ms <= dense_ms else "affine"
    probe_ms = tasks = coverage = child_rss = 0
    memo, prefix = None, []
    if 2 / 3 <= block_ms / dense_ms <= 1.5:
        tick = time.perf_counter()
        route, updated_ms, memo, prefix, tasks, coverage = pilot(
            nodes, addresses, compiled, ranks, visits, block_ms, dense_ms, guarded=mode == "guarded"
        )
        probe_ms = (time.perf_counter() - tick) * 1000
    decided = time.perf_counter()
    if route == "blocks":
        rest, _, _, _ = evaluate(nodes, addresses[len(prefix):], compiled, True, memo=memo)
        values = np.concatenate((np.asarray(prefix, dtype="<c16"), rest)) if prefix else rest
    else:
        del memo, prefix
        _, _, _, child_rss = measure([native, n, gates_file, depth, "affine", addr_file, out])
    end = time.perf_counter()
    if route == "blocks":
        values.tofile(out)
    print(f"{route},{(end-start)*1000:.6f},{(decided-start)*1000:.6f},"
          f"{(end-decided)*1000:.6f},{bits},{block_ms:.6f},{dense_ms:.6f},{child_rss},"
          f"{probe_ms:.6f},{tasks},{coverage:.9f},{updated_ms:.6f}")


if __name__ == "__main__":
    main()
