"""Qiskit Aer MPS adapter for the signed-cycle entropy benchmark."""

import math
import time

import numpy as np
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator


def _wide_amplitudes(mps, addresses):
    # Aer exposes each site's Gamma[0], Gamma[1] followed by its Lambda
    # diagonal. Contract only the physical index requested for each probe.
    sites, bonds = mps
    partial = np.ones((len(addresses), 1), dtype=np.complex128)
    for wire, (zero, one) in enumerate(sites):
        bits = np.fromiter(
            ((x >> wire) & 1 for x in addresses), dtype=bool, count=len(addresses)
        )
        result = np.empty((len(addresses), zero.shape[1]), dtype=np.complex128)
        result[~bits] = partial[~bits] @ zero
        result[bits] = partial[bits] @ one
        if wire < len(bonds):
            result *= bonds[wire]
        partial = result
    return partial[:, 0].tolist()


def run(n, signs, edges, targets, addresses, shots, seed, *, return_mps=False):
    start = time.perf_counter()
    circuit = QuantumCircuit(n, n)
    circuit.h(range(n))
    for wire, negative in enumerate(signs):
        if negative:
            circuit.z(wire)
    for a, b, turn in edges:
        circuit.cp(math.pi / 2 if turn == 1 else -math.pi / 2, a, b)
    for wire in targets:
        circuit.h(wire)
    # The native save_amplitudes binding takes uint64 basis addresses.
    if n <= 64 and not return_mps:
        circuit.save_amplitudes(addresses)
    else:
        circuit.save_matrix_product_state()
    circuit.measure(range(n), range(n))
    simulator = AerSimulator(
        method="matrix_product_state",
        precision="double",
        max_parallel_threads=1,
        mps_omp_threads=1,
        mps_lapack=True,
        matrix_product_state_truncation_threshold=0.0,
        zero_threshold=0.0,
    )
    result = simulator.run(circuit, shots=shots, seed_simulator=seed).result()
    if not result.success:
        raise RuntimeError(result.status)
    data = result.data(0)
    if n <= 64 and not return_mps:
        amplitudes = list(data["amplitudes"])
    else:
        amplitudes = _wide_amplitudes(data["matrix_product_state"], addresses)
    counts = result.get_counts().int_outcomes()
    measurements = time.perf_counter() - start, amplitudes, counts
    if return_mps:
        return *measurements, data["matrix_product_state"]
    return measurements
