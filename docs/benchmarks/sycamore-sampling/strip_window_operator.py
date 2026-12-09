"""Compile independent path components of one circuit window as exact MPOs."""
import argparse
from collections import Counter
import json
from pathlib import Path
import time

import cirq
import networkx as nx
import numpy as np

from depth_reference import DIGEST, load_circuit
from strip_mps import StripMPS


def compile_paths(wires, moments):
    graph = nx.Graph()
    graph.add_nodes_from(wires)
    order = {q: i for i, q in enumerate(wires)}
    uses = Counter()
    ops = [op for m in moments for op in m]
    for op in ops:
        if len(op.qubits) not in (1, 2) or not set(op.qubits) <= order.keys():
            raise ValueError("expected one- or two-wire gates on listed wires")
        if len(op.qubits) == 2:
            graph.add_edge(*op.qubits)
            uses[frozenset(op.qubits)] += 1
    blocks = []
    for component in nx.connected_components(graph):
        path = graph.subgraph(component)
        ends = [q for q in component if path.degree(q) <= 1]
        if not ends or max(dict(path.degree()).values()) > 2:
            raise ValueError("window component is not a path")
        start = min(ends, key=order.get)
        sequence = list(nx.dfs_preorder_nodes(path, start))
        # One crossing of each link certifies a bond of at most four for
        # the operator on this path, regardless of its single-wire angles.
        if any(uses[frozenset(edge)] != 1 for edge in path.edges):
            raise ValueError("path link used more than once in the window")
        aux = cirq.LineQubit.range(2 * len(sequence))
        pairs = list(zip(aux[::2], aux[1::2]))
        remap = {q: site[0] for q, site in zip(sequence, pairs)}
        choi = StripMPS(pairs, 4)
        choi.evolve([tuple(cirq.H(a) for a, b in pairs), tuple(cirq.CNOT(a, b) for a, b in pairs)])
        choi.evolve([[op.transform_qubits(remap.__getitem__) for op in ops if op.qubits[0] in component]])
        if choi.truncations:
            raise ArithmeticError("certified path lost Schmidt weight")
        mpo = [np.sqrt(2.) * t.reshape(t.shape[0], 2, 2, t.shape[-1]) for t in choi.a]
        blocks.append((sequence, mpo))
    return blocks


def dense_operator(mpo):
    state = np.ones((1, 1), dtype=np.complex128)
    for t in mpo:
        state = (state @ t.reshape(t.shape[0], -1)).reshape(-1, t.shape[-1])
    axes = tuple(range(0, 2 * len(mpo), 2)) + tuple(range(1, 2 * len(mpo), 2))
    return state.reshape((2, 2) * len(mpo)).transpose(axes).reshape(2**len(mpo), -1)


def check_window(wires, moments):
    start = time.perf_counter()
    blocks = compile_paths(wires, moments)
    built = time.perf_counter()
    worst = entries = stored = dense_bytes = max_rank = 0
    for labels, mpo in blocks:
        local = cirq.Circuit(cirq.Moment(op for op in m if op.qubits[0] in labels) for m in moments)
        reference = local.unitary(qubit_order=labels)
        actual = dense_operator(mpo)
        error = float(abs(actual - reference).max())
        assert error < 1e-12
        worst = max(worst, error)
        stored += sum(t.nbytes for t in mpo)
        dense_bytes += reference.nbytes
        entries += reference.size
        max_rank = max(max_rank, *(t.shape[-1] for t in mpo))
    return dict(component_widths=[len(labels) for labels, _ in blocks], max_bond=max_rank,
                operator_tensor_bytes=stored, dense_component_bytes=dense_bytes,
                checked_entries=entries, max_abs_error=worst, compile_seconds=built-start,
                validation_seconds=time.perf_counter()-built)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    args = p.parse_args()
    wires, moments = load_circuit(args.source)
    results = [dict(first_moment=i+1, **check_window(wires, moments[i:i+8]))
               for i in range(0, len(moments), 8)]
    print(json.dumps(dict(source_sha256=DIGEST, qubits=len(wires), moments=len(moments),
                          window=8, results=results), indent=2, allow_nan=False))
