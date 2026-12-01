"""Evaluate eight local Z expectations on gates read from the shared Stim file."""

import json
import sys
import time

method, path, width = sys.argv[1:]
n = int(width)
if method.startswith("aer"):
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Pauli
    from qiskit_aer import AerSimulator

    backend = AerSimulator(
        method={
            "aer-mps": "matrix_product_state",
            "aer-tab": "stabilizer",
            "aer-dense": "statevector",
        }[method],
        max_parallel_threads=1,
        matrix_product_state_truncation_threshold=0.0,
    )
    circuit = QuantumCircuit(n)
    add = {"H": circuit.h, "S": circuit.s, "CX": circuit.cx}
elif method == "ddsim":
    from mqt.core.dd import DDPackage, VectorDD
    from mqt.core.ir import QuantumComputation
    from mqt.ddsim import CircuitSimulator

    circuit = QuantumComputation(n)
    add = {"H": circuit.h, "S": circuit.s, "CX": circuit.cx}
else:
    from qulacs import QuantumCircuit, QuantumState, Observable

    circuit = QuantumCircuit(n)
    add = {
        "H": circuit.add_H_gate,
        "S": circuit.add_S_gate,
        "CX": circuit.add_CNOT_gate,
    }
with open(path) as f:
    for line in f:
        tokens = line.split()
        op = tokens[0]
        if op != "TICK":
            targets = iter(map(int, tokens[1:]))
            for q in targets:
                if op == "CX":
                    add[op](q, next(targets))
                else:
                    add[op](q)
queries = [i * (n - 1) // 7 for i in range(8)]
if method.startswith("aer"):
    for q in queries:
        circuit.save_expectation_value(Pauli("Z"), [q], label=str(q))
    start = time.perf_counter()
    result = backend.run(circuit, shots=1).result()
    if not result.success:
        raise RuntimeError(result.status)
    values = [float(result.data()[str(q)]) for q in queries]
elif method == "ddsim":
    obs = [QuantumComputation(n) for _ in queries]
    for q, o in zip(queries, obs):
        o.z(q)
    start = time.perf_counter()
    sim = CircuitSimulator(circuit)
    sim.simulate(0)
    # Contract the same prepared state for every observable.
    package = DDPackage(n)
    state = VectorDD.from_bytes(package, sim.get_constructed_dd().to_bytes())
    package.inc_ref_vec(state)
    values = [
        package.expectation_value(package.from_operation(o[0]), state) for o in obs
    ]
    package.dec_ref_vec(state)
else:
    obs = [Observable(n) for _ in queries]
    for q, o in zip(queries, obs):
        o.add_operator(1.0, f"Z {q}")
    start = time.perf_counter()
    state = QuantumState(n)
    circuit.update_quantum_state(state)
    values = [o.get_expectation_value(state) for o in obs]
print(time.perf_counter() - start, json.dumps(values))
