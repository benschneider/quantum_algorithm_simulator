"""Qulacs complex128 statevector with indexed readout and native seeded sampling."""

from collections import Counter
from time import perf_counter

from qulacs import QuantumCircuit, QuantumState
from qulacs.gate import DiagonalMatrix


def run(n, signs, edges, targets, addresses, shots, seed):
    start = perf_counter()
    circuit = QuantumCircuit(n)
    for q in range(n):
        circuit.add_H_gate(q)
    for q, sign in enumerate(signs):
        if sign:
            circuit.add_Z_gate(q)
    phases = {1: 1j, 3: -1j}
    for a, b, k in edges:
        circuit.add_gate(DiagonalMatrix([a, b], [1, 1, 1, phases[k]]))
    for q in targets:
        circuit.add_H_gate(q)
    state = QuantumState(n)
    circuit.update_quantum_state(state)
    amplitudes = [state.get_amplitude(address) for address in addresses]
    counts = dict(Counter(state.sampling(shots, seed)))
    return perf_counter() - start, amplitudes, counts
