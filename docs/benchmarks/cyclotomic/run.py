"""macOS replay. Requires NumPy and Qulacs. Run from the repository root."""
import ast
import csv
import os
from pathlib import Path
import subprocess

os.environ.update(RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", QULACS_NUM_THREADS="1")
import numpy as np
from qulacs import QuantumCircuit, QuantumState

exe = Path("crates/quantsim_core/target/release/examples/cyclotomic_dictionary")
work = Path("target/cyclotomic")
work.mkdir(parents=True, exist_ok=True)
subprocess.run(["cargo", "build", "--release", "--offline", "--locked", "--manifest-path",
                "crates/quantsim_core/Cargo.toml", "--example", "cyclotomic_dictionary"], check=True)


def reference(args, n):
    circuit = QuantumCircuit(n)
    for line in subprocess.check_output([exe, "ops", *args], text=True).splitlines():
        gate, wires = line.split(" ", 1)
        wires = ast.literal_eval(wires)
        {"H": circuit.add_H_gate, "ZPow": circuit.add_T_gate,
         "CX": circuit.add_CNOT_gate}[gate](*wires)
    state = QuantumState(n)
    circuit.update_quantum_state(state)
    return state.get_vector()


def shots(z):
    p = np.abs(z.astype(np.complex128)) ** 2
    cdf = np.cumsum(p)
    return np.searchsorted(cdf, np.random.default_rng(314159).random(1024) * cdf[-1], side="right")


with (work / "trials.csv").open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(["seed", "width", "rounds", "family", "method", "ms", "rss_mib", "palette_entries", "max_abs_error", "matched_shots"])
    for n, depths in [(16, (2, 4, 8)), (21, (2, 4))]:
        for family in ["phase", "interference"]:
            for rounds in depths:
                for j, seed in enumerate([53, 103, 197]):
                    args = [str(n), str(rounds), family, str(seed)]
                    ref = reference(args, n)
                    ref_shots = shots(ref)
                    routes = ["dense", "dictionary"]
                    if (j + rounds + n) % 2:
                        routes.reverse()
                    for method in routes:
                        path = work / "vector.bin"
                        with (work / "worker.log").open("w+") as log:
                            with subprocess.Popen([exe, method, *args, path], stdout=log) as worker:
                                _, status, usage = os.wait4(worker.pid, 0)
                                worker.returncode = os.waitstatus_to_exitcode(status)
                                assert worker.returncode == 0
                            log.seek(0)
                            ms, entries = log.read().strip().split(",")
                        peak = usage.ru_maxrss / 2**20  # macOS reports bytes
                        vector = np.fromfile(path, dtype="<c8")
                        assert len(vector) == 1 << n
                        error = np.max(abs(vector - ref))
                        assert error < 1e-5
                        writer.writerow([seed, n, rounds, family, method, ms, f"{peak:.2f}", entries, error, np.count_nonzero(shots(vector) == ref_shots)])
                        f.flush()
