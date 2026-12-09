"""Independent all-zero amplitudes for gate and wiring edits of the 24-moment prefix."""

import argparse
import json
from pathlib import Path
from time import perf_counter
import cirq
import cotengra as ct
import networkx as nx
import numpy as np

from amplitude_slicing import EDITOR


def edited_prefix(case):
    data = json.loads(EDITOR.read_text())
    layers = data["steps"][:24]
    if case == "angle":
        layers[2][0]["params"][0] += 0.19
    elif case == "directed":
        layers[10][0] = dict(id="CX", qubits=[1, 0], params=[])
    elif case == "link":
        layers[10][0]["qubits"] = [0, 52]
    elif case != "original":
        raise ValueError(case)
    q = cirq.LineQubit.range(data["num_qubits"])
    return q, decode_layers(layers, q)


def decode_layers(layers, q):
    constructors = {
        "FSim": cirq.FSimGate,
        "PhasedXPow": lambda a, b: cirq.PhasedXPowGate(phase_exponent=a, exponent=b),
        "XPow": lambda t: cirq.X**t,
        "YPow": lambda t: cirq.Y**t,
        "Rz": cirq.rz,
        "CX": lambda: cirq.CNOT,
    }
    return [
        cirq.Moment(
            constructors[op["id"]](*op["params"])(*(q[i] for i in op["qubits"]))
            for op in layer
        )
        for layer in layers
    ]


def check_template(source):
    from depth_reference import load_circuit

    wires, source_moments = load_circuit(source)
    data = json.loads(EDITOR.read_text())
    if [[q.col, q.row] for q in wires] != data["layout"]["positions"]:
        raise ValueError("Template wire order disagrees with the published coordinates")
    count = 0
    peak_error = 0.0
    for step, (src, editor) in enumerate(
        zip(source_moments, decode_layers(data["steps"], wires), strict=True), 1
    ):
        if len(src) != len(editor):
            raise ValueError(f"Gate count differs at step {step}")
        for gate in src.operations:
            other = editor.operation_at(gate.qubits[0])
            if other is None or (other.qubits != gate.qubits and not (
                isinstance(gate.gate, cirq.FSimGate) and other.qubits == gate.qubits[::-1]
            )):
                raise ValueError(f"Gate operands differ at step {step}: {gate}")
            error = np.max(np.abs(cirq.unitary(gate) - cirq.unitary(other)))
            if not error < 1e-12:
                raise ValueError(f"Gate changed at step {step}: {gate}, error {error}")
            peak_error = max(peak_error, float(error))
            count += 1
    return dict(moments=len(source_moments), gates=count, max_gate_matrix_error=peak_error)


def components(wires, moments):
    g = nx.Graph()
    g.add_nodes_from(wires)
    g.add_edges_from(op.qubits for m in moments for op in m if len(op.qubits) == 2)
    return [tuple(sorted(group)) for group in nx.connected_components(g)]


def reference(case):
    wires, moments = edited_prefix(case)

    def option(t):
        left, right = components(wires, moments[:t]), components(wires, moments[t:])
        return (sum(1 << len(g) for g in left + right), t, left, right)

    _, t, left, right = min(option(t) for t in range(1, len(moments)))
    if max(len(g) for g in left + right) > 16:
        raise ValueError("component wavefunction exceeds configured limit")
    arrays, inputs = [], []
    sim = cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
    for groups, layers, backward in (
        (left, moments[:t], False),
        (right, moments[t:], True),
    ):
        for group in groups:
            c = cirq.Circuit(
                cirq.Moment(op for op in m if op.qubits[0] in group) for m in layers
            )
            v = sim.simulate(
                cirq.inverse(c) if backward else c, qubit_order=group
            ).final_state_vector
            arrays.append((v.conj() if backward else v).reshape((2,) * len(group)))
            inputs.append([q.x for q in group])
    tree = ct.array_contract_tree(
        inputs,
        output=[],
        size_dict={q.x: 2 for q in wires},
        optimize=ct.RandomGreedyOptimizer(
            max_repeats=32, seed=41, parallel=False, accel=False
        ),
    )
    while tree.peak_size() * 16 > 64 << 20:
        tree.slice_(target_slices=tree.nslices * 2, seed=17)
    if tree.contraction_cost() > 12_000_000_000:
        raise RuntimeError("reference contraction exceeded work limit")
    z = complex(tree.contract(arrays))
    return dict(
        case=case,
        split_after_moments=t,
        max_component_qubits=max(map(len, left + right)),
        tree_peak_bytes=16 * int(tree.peak_size()),
        amplitude=[z.real, z.imag],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-template", type=Path, metavar="PINNED_SOURCE")
    args = parser.parse_args()
    if args.check_template:
        print(json.dumps(check_template(args.check_template), indent=2))
        raise SystemExit(0)
    results = []
    for case in ("original", "angle", "directed", "link"):
        tick = perf_counter()
        r = reference(case)
        results.append(dict(**r, seconds=perf_counter() - tick))
    print(json.dumps(results, indent=2, allow_nan=False))
