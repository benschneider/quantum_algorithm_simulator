"""Separate final-state capacity from errors accumulated during strip evolution."""
import argparse
import json
from pathlib import Path

import cirq
import numpy as np

from depth_reference import load_circuit


def final_compression(state, sizes, cap):
    rest = state
    left_rank = 1
    sites = []
    for size in sizes[:-1]:
        u, s, vh = np.linalg.svd(rest.reshape(left_rank * size, -1), full_matrices=False)
        keep = min(cap, len(s))
        sites.append(u[:, :keep].reshape(left_rank, size, keep))
        rest = s[:keep, None] * vh[:keep]
        left_rank = keep
    compressed = rest.reshape(left_rank, sizes[-1])
    for site in reversed(sites):
        compressed = np.tensordot(site, compressed, axes=(-1, 0))
    compressed = compressed.ravel()
    return compressed / np.linalg.norm(compressed)


def inspect(state, sizes, caps):
    weight = []
    dim = 1
    for size in sizes[:-1]:
        dim *= size
        s = np.linalg.svd(state.reshape(dim, -1), compute_uv=False)
        weight.append(np.cumsum(s**2))
    probabilities = abs(state)**2
    results = []
    for cap in caps:
        cuts = [float(w[min(len(w), cap) - 1]) for w in weight]
        approx = final_compression(state, sizes, cap)
        overlap = float(abs(np.vdot(state, approx))**2)
        assert overlap <= min(cuts) + 1e-12
        if cap >= max(map(len, weight)):
            np.testing.assert_allclose(approx, state, atol=1e-12, rtol=0)
        results.append(dict(cap=cap, per_cut_overlap_ceiling=cuts,
                            achieved_squared_overlap=overlap,
                            achieved_linear_xeb=float(len(state) * (probabilities @ (abs(approx)**2)) - 1)))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    args = parser.parse_args()
    wires, moments = load_circuit(args.source)
    patch = sorted((w for w in wires if 3 <= w.row <= 6 and 3 <= w.col <= 7), key=lambda w: (w.col, w.row))
    inside = set(patch)
    circuit = cirq.Circuit(cirq.Moment(op for op in m if inside.issuperset(op.qubits)) for m in moments)
    state = cirq.Simulator(dtype=np.complex128).simulate(circuit, qubit_order=patch).final_state_vector
    assert len(patch) == 20
    print(json.dumps(dict(qubits=20, orientation="columns", site_sizes=[16]*5,
                          reference_qubit_order=[wires.index(w) for w in patch],
                          final_state_compressions=inspect(state, [16]*5, [8, 16, 32, 64, 256])), indent=2))


if __name__ == "__main__":
    main()
