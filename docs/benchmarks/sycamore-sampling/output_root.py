"""Choose where to finish a pairwise tensor contraction when output legs stay open."""

from collections import Counter
from dataclasses import dataclass
from functools import cache
from math import prod

import cotengra as ct


@dataclass(frozen=True)
class Message:
    legs: int
    multiplications: int
    writes: int
    peak_lower_bound: int


def root_for_outputs(closed, inputs, output, cap, weight=64):
    """Score all roots of the existing unrooted tree. The specified outputs are unsliced."""
    n = len(inputs)
    if n < 2 or n != closed.N:
        raise ValueError("Root selection requires at least two matching input tensors")
    sizes = dict(closed.size_dict)
    sizes.update({i: 2 for i in output if i not in sizes})
    cut = set(closed.sliced_inds)
    if cut.intersection(output):
        raise ValueError("Keep output indices open")
    counts = Counter(k for row in inputs for k in row)
    if any(count != (1 if k in output else 2) for k, count in counts.items()) or any(
        len(set(row)) != len(row) for row in inputs
    ):
        raise ValueError("Expected pairwise tensor indices")
    if len(set(output)) != len(output) or not set(output) <= counts.keys():
        raise ValueError("Invalid output labels")
    outputs = set(output)
    if any(set(row) - outputs != set(old) for row, old in zip(inputs, closed.inputs)):
        raise ValueError(
            "Open outputs must preserve the closed tree's internal indices"
        )
    bits = {k: 1 << i for i, k in enumerate(counts.keys() - cut)}

    binary = all(sizes[k] == 2 for k in bits)

    @cache
    def entries(mask):
        if binary:
            return 1 << mask.bit_count()
        return prod(sizes[k] for k, bit in bits.items() if mask & bit)

    # Suppress the old scalar root, whose two children now share an edge.
    path = list(closed.get_ssa_path())
    graph = [[] for _ in range(2 * n - 2)]

    def connect(a, b):
        graph[a].append(b)
        graph[b].append(a)

    for j, (a, b) in enumerate(path[:-1], n):
        connect(j, a)
        connect(j, b)
    connect(*path[-1])

    def merge(a, b):
        legs = a.legs ^ b.legs
        # Both operands and their new result coexist at this merge, even
        # in a traversal that has already released every unrelated tensor.
        merge_entries = entries(a.legs) + entries(b.legs) + entries(legs)
        return Message(
            legs,
            a.multiplications + b.multiplications + entries(a.legs | b.legs),
            a.writes + b.writes + entries(legs),
            max(a.peak_lower_bound, b.peak_lower_bound, merge_entries),
        )

    # A directed message describes evaluating the entire component on its
    # side of an edge. Two tree passes compute all directed messages.
    parents = {0: -1}
    order = [0]
    for node in order:
        for child in graph[node]:
            if child != parents[node]:
                parents[child] = node
                order.append(child)
    messages = {}

    def send(node, to):
        if node < n:
            mask = sum(bits[i] for i in inputs[node] if i not in cut)
            msg = Message(mask, 0, 0, entries(mask))
        else:
            msg = merge(*(messages[v, node] for v in graph[node] if v != to))
        messages[node, to] = msg

    for node in reversed(order[1:]):
        send(node, parents[node])
    for node in order:
        for child in graph[node]:
            if child != parents[node]:
                send(node, child)

    candidates = []
    for node in order[1:]:
        par = parents[node]
        msg = merge(messages[node, par], messages[par, node])
        if 16 * msg.peak_lower_bound <= cap:
            candidates.append(
                (msg.multiplications + weight * msg.writes, node, par, msg)
            )

    for _, node, par, msg in sorted(candidates):
        # Emit each child before its consumer with the new root on (node,par).
        parents = {node: par, par: node}
        order = [node, par]
        for v in order:
            for w in graph[v]:
                if w != parents[v]:
                    parents[w] = v
                    order.append(w)
        sequence = []
        ids = {}
        for v in reversed(order):
            if v < n:
                ids[v] = v
            else:
                ids[v] = n + len(sequence)
                sequence.append(tuple(ids[w] for w in graph[v] if w != parents[v]))
        sequence.append((ids[node], ids[par]))
        t = ct.ContractionTree.from_path(inputs, output, sizes, ssa_path=sequence)
        for info in closed.sliced_inds.values():
            t.remove_ind_(info.ind, project=info.project)
        assert t.nslices * msg.multiplications == t.contraction_cost()
        assert t.nslices * msg.writes == t.total_write()
        if 16 * t.peak_size() <= cap:
            return t
    return None
