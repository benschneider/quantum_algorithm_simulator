"""Independent dense Qulacs worker. Receive the same f64 parameters as Rust."""

import math
from pathlib import Path
import sys
from time import perf_counter_ns

from qulacs import Observable, ParametricQuantumCircuit, QuantumState


def main():
    mode, width, path, coefficients = sys.argv[1:]
    n = int(width)
    points = [
        list(map(float, row.split())) for row in Path(path).read_text().splitlines()
    ]
    state = QuantumState(n)
    circuit = ParametricQuantumCircuit(n)
    obs = Observable(n)
    if n == 2:
        circuit.add_X_gate(0)
        circuit.add_parametric_RY_gate(1, 0)
        circuit.add_CNOT_gate(1, 0)
        for weight, term in zip(
            map(float, coefficients.split()),
            ["", "Z 0", "Z 1", "Z 0 Z 1", "X 0 X 1", "Y 0 Y 1"],
            strict=True,
        ):
            obs.add_operator(weight, term)
    else:
        for layer in range(3):
            for q in range(n):
                circuit.add_parametric_RY_gate(q, 0)
                circuit.add_RZ_gate(q, -(0.27 + 0.07 * q + 0.11 * layer))
            for q in range(n - 1):
                circuit.add_CZ_gate(q, q + 1)
        for q in range(n):
            obs.add_operator(-0.7, f"X {q}")
            if q + 1 < n:
                obs.add_operator(-1.0, f"Z {q} Z {q + 1}")

    def energy():
        state.set_zero_state()
        circuit.update_quantum_state(state)
        return obs.get_expectation_value_single_thread(state)

    def evaluate(params):
        # Qulacs uses the opposite rotation sign, including for its derivative.
        for i, theta in enumerate(params):
            circuit.set_parameter(i, -theta)
        values = [energy()]
        if mode == "adjoint":
            values.extend(-g for g in circuit.backprop(obs))
        elif mode == "shift":
            for i, theta in enumerate(params):
                circuit.set_parameter(i, -(theta + math.pi / 2))
                plus = energy()
                circuit.set_parameter(i, -(theta - math.pi / 2))
                values.append((plus - energy()) / 2)
                circuit.set_parameter(i, -theta)
        else:
            raise ValueError(mode)
        return values

    evaluate(points[0])
    start = perf_counter_ns()
    rows = [evaluate(params) for params in points]
    print(perf_counter_ns() - start)
    for row in rows:
        print(*row)


if __name__ == "__main__":
    main()
