"""Exact operator Schmidt spectra across strip cuts with independent crossings."""
import argparse
import json
from pathlib import Path

import cirq
import networkx as nx
import numpy as np

from depth_reference import DIGEST, load_circuit


def weights_across_cut(operations, left):
    # If the interaction component crosses the cut only once, all of its other
    # gates are left/right unitaries before or after that crossing. They preserve
    # its operator Schmidt spectrum. Disjoint components tensor-multiply spectra.
    graph = nx.Graph()
    crossings = []
    for op in operations:
        if not cirq.has_unitary(op) or len(op.qubits) not in (1, 2):
            raise ValueError("expected one- or two-wire unitaries")
        if len(op.qubits) == 2:
            a, b = op.qubits
            graph.add_edge(a, b)
            if (a in left) != (b in left):
                crossings.append(op)
    owners = {q: i for i, component in enumerate(nx.connected_components(graph)) for q in component}
    if len({owners[op.qubits[0]] for op in crossings}) != len(crossings):
        raise ValueError("multiple crossings in one connected component")
    weights = np.ones(1)
    for op in crossings:
        gate = cirq.unitary(op).reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
        values = np.linalg.svd(gate, compute_uv=False)
        weights = np.outer(weights, values**2 / 4.).ravel()
    np.testing.assert_allclose(weights.sum(), 1., atol=1e-12, rtol=0.)
    return len(crossings), np.sort(weights)[::-1]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    args = p.parse_args()
    wires, moments = load_circuit(args.source)
    columns = sorted({q.col for q in wires})
    rows = []
    for start in range(0, len(moments), 8):
        ops = [op for moment in moments[start:start + 8] for op in moment]
        for cut in columns[:-1]:
            crossings, weights = weights_across_cut(ops, {q for q in wires if q.col <= cut})
            cumulative = np.cumsum(weights)
            rows.append(dict(first_moment=start + 1, last_moment=min(len(moments), start + 8),
                             after_column=int(cut), crossings=crossings,
                             positive_weights=int(np.count_nonzero(weights > 0.)),
                             rank_for_99_percent=int(1 + np.searchsorted(cumulative, .99)),
                             mass_at_32=float(weights[:32].sum()),
                             smallest_weight=float(weights[-1])))
    print(json.dumps(dict(source_sha256=DIGEST, spectrum="normalized squared operator Schmidt values",
                          cuts=rows), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
