"""Independent ideal <0|U|0> references from the pinned Cirq circuit.

Uses Cirq's dense simulator for disconnected prefixes and its Quimb adapter
for a closed tensor network. Zero projections and rewrites are exact up to
complex128 arithmetic. Run each requested step in a fresh process. Use
--partition at steps 36, 40 and 44. Reference software: cirq-core 1.7.0,
quimb 1.16.0, cotengra 0.8.4, kahypar 1.3.7, NumPy 2.5.5.
"""
import argparse
import json
import math
import resource
import sys
from pathlib import Path

import cirq
import cotengra as ctg
import networkx as nx
import numpy as np
import quimb.tensor as qtn
from cirq.contrib.quimb import circuit_to_tensors

from depth_reference import load_circuit, simulate


def peak_bytes():
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def zero_bra_prefix(moments):
    """Remove trailing layers for which <0...0| is a left eigenvector."""
    factor = 1 + 0j
    end = len(moments)
    while end:
        rows = [cirq.unitary(op)[0] for op in moments[end - 1]]
        if any(np.any(r[1:] != 0) for r in rows):
            break
        factor *= math.prod(r[0] for r in rows)
        end -= 1
    return moments[:end], factor


def dense_components(qubits, moments):
    graph = nx.Graph()
    graph.add_nodes_from(qubits)
    graph.add_edges_from(op.qubits for m in moments for op in m if len(op.qubits) == 2)
    components = list(nx.connected_components(graph))
    if max(map(len, components)) > 16:
        return None
    simulator = cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
    value = 1 + 0j
    for group in components:
        local = [cirq.Moment(op for op in m if op.qubits[0] in group) for m in moments]
        state = simulate(simulator, local, [q for q in qubits if q in group])
        value *= state[0]
    return value


def reference(source, step, partition=False):
    qubits, moments = load_circuit(source)
    prefix, factor = zero_bra_prefix(moments[:step])
    direct = dense_components(qubits, prefix)
    # Use the published prefix without the eigenvector reduction in this path.
    tensors, ends, _ = circuit_to_tensors(cirq.Circuit(moments[:step]), qubits)
    bras = [qtn.Tensor(np.array([1., 0.]), inds=(f'i{ends[q]}_q{q}',)) for q in qubits]
    network = qtn.TensorNetwork(tensors + bras)
    network.full_simplify_(output_inds=(), atol=0.)
    if partition:
        optimizer = ctg.HyperOptimizer(
            methods=["kahypar"], max_repeats=30, parallel=False, optlib="random",
            seed=19, minimize="flops", on_trial_error="raise",
        )
    else:
        optimizer = ctg.RandomGreedyOptimizer(max_repeats=32, seed=1, parallel=False, accel=False)
    tree = network.contraction_tree(output_inds=(), optimize=optimizer)
    if partition:
        tree.subtree_reconfigure_(maxiter=128, subtree_size=8, seed=657)
        while tree.peak_size() * 16 > 144 * 2**20:
            tree.slice_(target_slices=tree.nslices * 2, seed=7232)
    # Reserve room for interpreter, BLAS copies and an additional working tensor.
    live = int(tree.peak_size()) * 16
    operations = int(tree.contraction_cost())
    result = {"step": step, "Cirq_dense": None, "Cirq_Quimb": None,
              "slices": tree.nslices, "tree_bytes": live, "tree_multiplications": operations}
    if direct is not None:
        direct *= factor
        result["Cirq_dense"] = [float(direct.real), float(direct.imag)]
    if peak_bytes() + 5 * live < 1024**3 and operations <= (180_000_000_000 if partition else 4_000_000_000):
        value = complex(network.contract(output_inds=(), optimize=tree))
        result["Cirq_Quimb"] = [value.real, value.imag]
        if direct is not None:
            np.testing.assert_allclose(value, direct, atol=1e-25, rtol=5e-12)
    result["reference_peak_rss_bytes"] = peak_bytes()
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("step", type=int, choices=range(1, 82))
    parser.add_argument("--partition", action="store_true",
                        help="Use a partition search and slicing for the deeper reference.")
    args = parser.parse_args()
    print(json.dumps(reference(args.source, args.step, args.partition), allow_nan=False))
