"""MQT DDSIM native decision-diagram evolution, amplitude lookup and sampling."""

import math
import time

from mqt.core.ir import QuantumComputation
from mqt.ddsim import CircuitSimulator


def run(n, signs, edges, targets, addresses, shots, seed):
    start = time.perf_counter()
    circuit = QuantumComputation(n)
    for q in range(n):
        circuit.h(q)
    for q, sign in enumerate(signs):
        if sign:
            circuit.z(q)
    for a, b, turn in edges:
        circuit.cp(math.pi / 2 if turn == 1 else -math.pi / 2, a, b)
    for q in targets:
        circuit.h(q)

    simulator = CircuitSimulator(circuit, approximation_step_fidelity=1.0, seed=seed)
    counts = simulator.simulate(shots)
    state = simulator.get_constructed_dd()
    # The DD decision at string position q selects the bit on physical wire q.
    amplitudes = [state.get_amplitude(n, format(x, f"0{n}b")[::-1]) for x in addresses]
    samples = {int(bits, 2): count for bits, count in counts.items()}
    return time.perf_counter() - start, amplitudes, samples
