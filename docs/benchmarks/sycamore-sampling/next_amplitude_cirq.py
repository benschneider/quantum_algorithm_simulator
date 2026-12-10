"""Independent local tensors for the fully mixing output boundary at a layer of single-wire rotations."""
import itertools
import json

import cirq
import numpy as np

from amplitude_slicing import EDITOR
from depth_reference import load_circuit


def source_tensors(path, depth=45, *, output_word=0):
    data = json.loads(EDITOR.read_text())
    qubits, moments = load_circuit(path)
    if output_word < 0 or output_word.bit_length() > len(qubits):
        raise ValueError("Output outside the register")
    bits = {q: (output_word >> i) & 1 for i, q in enumerate(qubits)}
    assert [[q.col, q.row] for q in qubits] == data["layout"]["positions"]
    assert len(moments[depth - 1]) == len(qubits)
    inputs, arrays = prefix_tensors(qubits, moments[:depth], data["steps"][:depth], output_word)
    phases = []
    phase = 1 + 0j
    for moment in moments[depth:depth+3]:
        for op in moment:
            i = sum(bits[q] << j for j, q in enumerate(reversed(op.qubits)))
            row = cirq.unitary(op)[i]
            if np.any(row[:i]) or np.any(row[i + 1:]):
                return inputs, arrays, phases
            phase *= row[i]
        phases.append(phase)
    return inputs, arrays, phases


def prefix_tensors(qubits, moments, layers, word, open_wires=()):
    """Fuse prefix gates in Cirq, leaving specified terminal rows open."""
    pending = [[] for _ in qubits]
    last = [None] * len(qubits)
    labels = itertools.count()
    arrays, inputs = [], []
    for layer, moment in zip(layers, moments, strict=True):
        assert len(layer) == len(moment)
        for location in layer:
            ws = location["qubits"]
            op = moment.operation_at(qubits[ws[0]])
            assert set(op.qubits) == {qubits[w] for w in ws}
            if len(ws) == 1:
                pending[ws[0]].append(op)
                continue
            a, b = ws
            # Cirq forms the operator on this pair from the published gates.
            unitary = cirq.Circuit(pending[a], pending[b], op).unitary(
                qubit_order=[qubits[a], qubits[b]])
            prev = [last[a], last[b]]
            last[a], last[b] = next(labels), next(labels)
            inputs.append([last[a], last[b], *(i for i in prev if i is not None)])
            axes = tuple(slice(None) if i is not None else 0 for i in prev)
            arrays.append(unitary.reshape(2, 2, 2, 2)[:, :, *axes])
            pending[a].clear()
            pending[b].clear()
    for w, q in enumerate(qubits):
        assert last[w] is not None
        unitary = cirq.Circuit(pending[w]).unitary(qubit_order=[q])
        if w in open_wires:
            inputs.append([next(labels), last[w]])
            arrays.append(unitary)
        else:
            inputs.append([last[w]])
            arrays.append(unitary[(word >> w) & 1])
    return inputs, arrays
