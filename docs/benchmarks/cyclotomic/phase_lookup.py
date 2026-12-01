"""Replay phase lookup and transition measurements from the repository root."""
import ast
import csv
import os
from pathlib import Path
import subprocess

os.environ.update(OMP_NUM_THREADS="1", QULACS_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RAYON_NUM_THREADS="1")
import numpy as np
from qulacs import QuantumCircuit, QuantumState

exe = Path("crates/quantsim_core/target/release/examples/cyclotomic_dictionary")
work = Path("target/cyclotomic/phase-lookup")
work.mkdir(parents=True, exist_ok=True)
subprocess.run(["cargo", "build", "--offline", "--locked", "--release", "--manifest-path",
                "crates/quantsim_core/Cargo.toml", "--example", "cyclotomic_dictionary"], check=True)


def check_steps(args, n):
    subprocess.run([exe, "transition", *args, work], check=True)
    ops = subprocess.check_output([exe, "ops", *args], text=True).splitlines()
    circuit = QuantumCircuit(n)
    for op in ops:
        gate, indices = op.split(" ", 1)
        wires = ast.literal_eval(indices)
        {"H": circuit.add_H_gate, "ZPow": circuit.add_T_gate,
         "CX": circuit.add_CNOT_gate}[gate](*wires)
    count = circuit.get_gate_count()
    circuit.add_H_gate(n // 2)
    circuit.add_CNOT_gate(n // 2, 0)
    state = QuantumState(n)
    start = 0
    for stop, name in [(count - n // 2, "last-t"), (count, "last-cx"),
                       (count + 1, "after-h"), (count + 2, "after-cx")]:
        circuit.update_quantum_state(state, start, stop)
        start = stop
        actual = np.fromfile(work / name, dtype="<c8")
        assert actual.size == 1 << n
        error = np.max(np.abs(actual - state.get_vector()))
        assert error < 1e-8
        yield name, error


with (work / "timings.csv").open("w") as times, (work / "errors.csv").open("w") as errors:
    timing = csv.writer(times, lineterminator="\n")
    checks = csv.writer(errors, lineterminator="\n")
    timing.writerow(["width", "rounds", "seed", "trial", "method", "build_us", "single_ns", "batch1024_us", "export_ms"])
    checks.writerow(["width", "rounds", "seed", "checkpoint", "max_abs"])
    for width, depths in [(16, [2, 4, 8]), (21, [2, 4])]:
        for rounds in depths:
            for j, seed in enumerate((53, 103, 197)):
                args = [str(width), str(rounds), "phase", str(seed)]
                for trial in range(3):
                    routes = ["labels", "section"]
                    if (trial+j) % 2:
                        routes.reverse()
                    for route in routes:
                        result = subprocess.check_output([exe, route, *args], text=True)
                        timing.writerow([width, rounds, seed, trial, route, *result.strip().split(",")])
                for name, error in check_steps(args, width):
                    checks.writerow([width, rounds, seed, name, error])
