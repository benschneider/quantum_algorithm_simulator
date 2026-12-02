"""Time the 21-wire dense fixture and check its full state across thread counts."""

import argparse
import csv
import hashlib
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter

import run


def aer_trial(operations, threads):
    import numpy as np
    from qiskit import QuantumCircuit
    from qiskit_aer import AerSimulator

    circuit = QuantumCircuit(21)
    for line in operations.read_text().splitlines():
        _, gate, a, b = line.split()
        if gate == "CX":
            circuit.cx(int(a), int(b))
        else:
            getattr(circuit, gate.lower())(float(np.float32(b)), int(a))
    circuit.save_statevector()
    sim = AerSimulator(method="statevector", precision="single", max_parallel_threads=threads)
    start = perf_counter()
    result = sim.run(circuit, shots=1).result()
    vector = np.asarray(result.data()["statevector"], dtype=np.complex64)
    probabilities = vector.real**2 + vector.imag**2
    elapsed_ms = (perf_counter() - start) * 1000
    assert result.results[0].metadata["parallel_state_update"] == threads
    assert abs(probabilities.sum(dtype=np.float64) - 1.0) < 1e-5
    print(elapsed_ms)


def sweep(baseline, include_aer):
    run.WORK = run.ROOT / "target/dense-thread-scaling"
    run.WORK.mkdir(parents=True, exist_ok=True)
    run.fixture(21)
    run.build()
    candidate, *fixture_args = run.args(21, 8, "dense")
    workers = {"quantsim": candidate}
    if baseline:
        workers["baseline"] = str(baseline.resolve())
    dump = run.WORK / "thread-vector.bin"
    digest = None
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["trial", "simulator", "threads", "milliseconds"])
    for trial in range(5):
        counts = [1, 2, 4, 8]
        start = trial % len(counts)
        cases = []
        for i, n in enumerate(counts[start:] + counts[:start]):
            versions = list(workers)
            if (trial + i) % 2:
                versions.reverse()
            cases.extend((version, n) for version in versions)
        if include_aer:
            cases.insert(trial % (len(cases) + 1), ("aer", 8))
        for backend, n in cases:
            env = dict(os.environ, RAYON_NUM_THREADS=str(n), OMP_NUM_THREADS=str(n),
                       OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
            if backend == "aer":
                cmd = [sys.executable, __file__, "--aer-worker", str(run.WORK / "21.ops"), str(n)]
                ms = float(subprocess.check_output(cmd, env=env, text=True))
            else:
                cmd = [workers[backend], *fixture_args]
                if trial == 0:
                    cmd.append(str(dump))
                result = subprocess.run(cmd, env=env, text=True, capture_output=True, check=True)
                ms = int(result.stdout.splitlines()[0].split(",")[2]) / 1e6
                if trial == 0:
                    assert dump.stat().st_size == (1 << 21) * 16
                    current = hashlib.sha256(dump.read_bytes()).digest()
                    assert digest is None or digest == current, (backend, n)
                    digest = current
            writer.writerow([trial + 1, backend, n, round(ms, 6)])
            sys.stdout.flush()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--aer-worker"]:
        aer_trial(Path(sys.argv[2]), int(sys.argv[3]))
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--baseline-worker", type=Path, help="previous build of worker.rs")
        parser.add_argument("--aer", action="store_true", help="include Qiskit Aer at 8 threads")
        options = parser.parse_args()
        sweep(options.baseline_worker, options.aer)
