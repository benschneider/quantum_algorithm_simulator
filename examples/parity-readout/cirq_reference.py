"""Cirq reference for the ordinary editor's correlated CNOT parity regression."""
import json
from pathlib import Path

import cirq
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "crates/quantsim_ui/tests/data/affine-parity-echo.json"


def reference(data):
    qubits = cirq.LineQubit.range(data["num_qubits"])
    moments = []
    for step in data["steps"]:
        gates = []
        for op in step:
            wires = [qubits[i] for i in op["qubits"]]
            if op["id"] == "Ry":
                gate = cirq.ry(float(np.float32(op["params"][0])))
            else:
                gate = {"H": cirq.H, "CZ": cirq.CZ, "CX": cirq.CNOT}[op["id"]]
            gates.append(gate.on(*wires))
        moments.append(cirq.Moment(gates))

    sim = cirq.Simulator(dtype=np.complex128)
    results = {}
    for name, columns in [("original", moments), ("last_cnot_removed", moments[:-1])]:
        state = sim.simulate(cirq.Circuit(columns), qubit_order=qubits).final_state_vector
        probabilities = np.abs(state.reshape((2,) * len(qubits))) ** 2
        results[name] = [
            float(np.take(probabilities, 1, axis=q).sum()) for q in range(len(qubits))
        ]
    return results


if __name__ == "__main__":
    print(json.dumps({"cirq": cirq.__version__, "wire_one": reference(json.loads(FIXTURE.read_text()))}, indent=2))
