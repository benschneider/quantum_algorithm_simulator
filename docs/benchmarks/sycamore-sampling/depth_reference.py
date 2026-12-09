"""Exact ideal probabilities and early entropies from the pinned 2019 Cirq data.

Usage: python depth_reference.py SOURCE.py --marginals output.json > depth.csv
Requires cirq-core and NumPy. SOURCE.py is parsed as data; see README.md.
"""

import argparse
import ast
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import cirq
import networkx as nx
import numpy as np

DIGEST = "560a0bfb071a7299f69d220e3a28f29f6a98480d91bcd1fc0cb7d99e78866359"
MAX_WIRES = 16
DEPTHS = (1, 4, 8, 10, 11, 12, 15, 16, 20, 24, 28, 32, 40, 48, 81)


def coordinate(node):
    assert ast.unparse(node.func) == "cirq.GridQubit"
    return cirq.GridQubit(*(ast.literal_eval(arg) for arg in node.args))


def load_circuit(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Input does not match the published seed-0 circuit")
    assignments = {n.targets[0].id: n.value for n in ast.parse(raw).body
                   if isinstance(n, ast.Assign)}
    qubits = [coordinate(node) for node in assignments["QUBIT_ORDER"].elts]
    moments = []
    for moment in assignments["CIRCUIT"].keywords[0].value.elts:
        ops = []
        for call in moment.keywords[0].value.elts:
            expr = call.func.value
            if isinstance(expr, ast.BinOp):
                gate = {"cirq.X": cirq.X, "cirq.Y": cirq.Y}[ast.unparse(expr.left)]
                gate = gate ** ast.literal_eval(expr.right)
            elif ast.unparse(expr.func) == "cirq.Rz":
                angle = expr.args[0]
                assert ast.unparse(angle.left) == "np.pi" and isinstance(angle.op, ast.Mult)
                gate = cirq.rz(math.pi * ast.literal_eval(angle.right))
            else:
                constructor = {"cirq.FSimGate": cirq.FSimGate,
                               "cirq.PhasedXPowGate": cirq.PhasedXPowGate}[ast.unparse(expr.func)]
                gate = constructor(**{kw.arg: ast.literal_eval(kw.value) for kw in expr.keywords})
            ops.append(gate.on(*(coordinate(q) for q in call.args)))
        moments.append(cirq.Moment(ops))
    assert len(qubits) == 53 and len(moments) == 81
    return qubits, moments


def entropy(weights):
    positive = weights[weights > 0]
    return -float(positive @ np.log2(positive))


def simulate(simulator, moments, wires):
    if len(wires) > MAX_WIRES:
        raise ValueError("Reference state exceeds the per-solve limit")
    result = simulator.simulate(cirq.Circuit(moments), qubit_order=wires)
    state = result.final_state_vector
    np.testing.assert_allclose(np.linalg.norm(state), 1, rtol=0, atol=1e-12)
    return state


def component_entropies(simulator, prefix, qubits):
    graph = nx.Graph()
    graph.add_nodes_from(qubits)
    graph.add_edges_from(op.qubits for moment in prefix for op in moment if len(op.qubits) == 2)
    components = list(nx.connected_components(graph))
    width = max(map(len, components))
    if width > MAX_WIRES:
        return width, None, None
    joint_bits = cut_bits = 0
    for component in components:
        wires = [q for q in qubits if q in component]
        moments = [cirq.Moment(op for op in m if op.qubits[0] in component) for m in prefix]
        state = simulate(simulator, moments, wires)
        joint_bits += entropy(abs(state) ** 2)
        # Wire order already groups q0..25 before q26..52.
        left = len(component.intersection(qubits[:26]))
        singular_values = np.linalg.svd(state.reshape(2**left, -1), compute_uv=False)
        cut_bits += entropy(singular_values**2)
    return width, joint_bits, max(cut_bits, 0)


def marginal(simulator, prefix, qubits, target):
    cone = {target}
    selected = []
    for moment in reversed(prefix):
        ops = [op for op in moment if not cone.isdisjoint(op.qubits)]
        for op in ops:
            cone.update(op.qubits)
        if ops:
            selected.append(cirq.Moment(ops))
    n = len(cone)
    if n > MAX_WIRES:
        return n, None
    ordered = [q for q in qubits if q in cone]
    state = simulate(simulator, reversed(selected), ordered)
    tensor = state.reshape((2,) * n)
    return n, float(np.sum(abs(tensor.take(1, axis=ordered.index(target))) ** 2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--marginals", type=Path)
    parser.add_argument("--depths", nargs="+", type=int, default=DEPTHS, choices=range(1, 82))
    args = parser.parse_args()
    qubits, moments = load_circuit(args.source)
    simulator = cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["step", "largest_component", "joint_measurement_bits", "cut_entropy_bits",
                     "min_cone", "median_cone", "max_cone", "wire_probabilities_computed", "q3_p1"])
    marginals = {}
    for depth in args.depths:
        prefix = moments[:depth]
        width, joint, cut = component_entropies(simulator, prefix, qubits)
        results = [marginal(simulator, prefix, qubits, q) for q in qubits]
        sizes, probs = zip(*results)
        marginals[depth] = probs
        writer.writerow([depth, width, joint, cut, min(sizes), sorted(sizes)[26],
                         max(sizes), sum(p is not None for p in probs), probs[3]])
        sys.stdout.flush()
    if args.marginals:
        args.marginals.write_text(json.dumps(marginals, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
