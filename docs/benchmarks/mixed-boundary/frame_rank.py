"""Measure the middle-cut Schmidt spectrum in a fixed moving Clifford frame."""
import csv
import sys

from run import fixture  # Also sets the single-worker environment before imports.
import numpy as np
from qulacs import QuantumCircuit, QuantumState


def append(circuit, fields):
    name, q, *args = fields
    q = int(q)
    if name == "CX":
        circuit.add_CNOT_gate(q, int(args[0]))
    elif name in ("H", "T"):
        getattr(circuit, f"add_{name}_gate")(q)
    elif name in ("Ry", "Rz"):
        getattr(circuit, "add_" + name.upper() + "_gate")(q, -float(np.float32(args[0])))
    else:
        raise ValueError(f"Unsupported gate {name}")


def middle_cut(state, n):
    s = np.linalg.svd(state.get_vector().reshape(1 << (n // 2), -1), compute_uv=False)
    # Report numerical rank and the norm fraction outside the best rank-64 cut.
    weights = s**2
    return int((s > 1e-10).sum()), float(weights[64:].sum() / weights.sum())


def measure(n):
    ops = [op.split() for op in fixture(n, 53, "mixed")]
    round_length = 2 * n + n // 2
    prep = len(ops) - 5 * round_length
    for rounds in (0, 1, 2, 5):
        gates = ops[:prep + rounds * round_length]
        physical = QuantumCircuit(n)
        frame = QuantumCircuit(n)
        for op in gates:
            append(physical, op)
            if op[0] in ("H", "CX"):
                append(frame, op)
        state = QuantumState(n)
        physical.update_quantum_state(state)
        physical_rank, _ = middle_cut(state, n)
        coefficients = state.copy()
        frame.get_inverse().update_quantum_state(coefficients)
        frame_rank, tail = middle_cut(coefficients, n)
        frame.update_quantum_state(coefficients)
        err = np.max(np.abs(state.get_vector() - coefficients.get_vector()))
        assert err < 1e-12
        yield n, rounds, physical_rank, frame_rank, tail, err


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["qubits", "rounds", "physical_rank", "frame_rank", "frame_weight_beyond_64", "round_trip_max_abs_error"])
    for width in map(int, sys.argv[1:] or ("18", "22")):
        writer.writerows(measure(width))
        sys.stdout.flush()
