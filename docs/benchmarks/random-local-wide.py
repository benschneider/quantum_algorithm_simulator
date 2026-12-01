"""Seeded local non-Clifford sweep, macOS fresh-process RSS.
Use target/qedc-env/bin/python random-local-wide.py (from the repo root; supply full script path).
Python environments under target/ are qedc-env (Aer/psutil), mqt-ising, and qulacs-venv.
Build the Rust worker with: python3 docs/benchmarks/random-local-wide.py --build. Set RANDOM_LOCAL_WIDTHS or
RANDOM_LOCAL_MODES for a subset. RANDOM_LOCAL_TIMEOUT_S and RANDOM_LOCAL_RSS_GIB override the default 45 s and 2 GiB resource limits. No backend-specific circuit optimization is applied.
"""

import cmath
import csv
import math
import os
import random
import signal
import sys
import time
from pathlib import Path

BASE = Path("target/randomwide")
SEED = 20261129
GIB = 1024**3
MODES = ("auto", "mps", "ddsim", "aer-mps", "qulacs", "aer-dense", "dense", "stim")


def workload(n):
    rng = random.Random(SEED + n)
    return [
        (
            0 if rng.random() < 0.33 else rng.randrange(160, 360) / 256,
            rng.randrange(-120, 120) / 256,
            rng.choice((-1, 1)) * rng.randrange(80, 310) / 256,
        )
        for _ in range(n)
    ]


def expected(rows, q):
    # The single-wire X coherence acquires one conditional phase per occupied neighbor.
    theta, phi, _ = rows[q]
    coherence = cmath.exp(1j * phi) * math.sin(theta or math.pi / 2)
    for j in (q - 1, q + 1):
        if 0 <= j < len(rows):
            p = math.sin((rows[j][0] or math.pi / 2) / 2) ** 2
            coherence *= 1 - p + p * cmath.exp(1j * rows[min(j, q)][2])
    return coherence.real


def external(mode, n):
    rows = workload(n)
    probes = [0, n // 2, n - 1]
    if mode == "ddsim":
        from mqt.core.dd import DDPackage, VectorDD
        from mqt.core.ir import QuantumComputation
        from mqt.ddsim import CircuitSimulator

        circ = QuantumComputation(n)
    elif mode == "qulacs":
        from qulacs import QuantumCircuit, QuantumState, Observable
        from qulacs.gate import DiagonalMatrix

        circ = QuantumCircuit(n)
    else:
        from qiskit import QuantumCircuit
        from qiskit.quantum_info import Pauli
        from qiskit_aer import AerSimulator

        circ = QuantumCircuit(n)
    for q, (theta, _, _) in enumerate(rows):
        if mode == "qulacs":
            if theta:
                circ.add_RY_gate(q, -theta)
            else:
                circ.add_H_gate(q)
        elif theta:
            circ.ry(theta, q)
        else:
            circ.h(q)
    for q, (_, phi, _) in enumerate(rows):
        if mode == "qulacs":
            circ.add_RZ_gate(q, -phi)
        else:
            circ.rz(phi, q)
    for q, (_, _, edge) in enumerate(rows[:-1]):
        if mode == "qulacs":
            gate = DiagonalMatrix(
                [q, q + 1], [1 + 0j, 1 + 0j, 1 + 0j, cmath.exp(1j * edge)]
            )
            circ.add_gate(gate)
        else:
            circ.cp(edge, q, q + 1)
    if mode == "ddsim":
        obs = []
        for q in probes:
            term = QuantumComputation(n)
            term.x(q)
            obs.append(term)
    elif mode == "qulacs":
        obs = []
        for q in probes:
            term = Observable(n)
            term.add_operator(1, f"X {q}")
            obs.append(term)
    else:
        sim = AerSimulator(
            method="matrix_product_state" if mode == "aer-mps" else "statevector",
            matrix_product_state_truncation_threshold=0.0,
            max_parallel_threads=1,
        )
        for q in probes:
            circ.save_expectation_value(Pauli("X"), [q], label=str(q))
    start = time.perf_counter()
    if mode == "ddsim":
        sim = CircuitSimulator(circ)
        # DDSIM's public expectation_value repeats evolution for each observable.
        # Transfer the compact DD once to MQT Core for multiple contractions.
        sim.simulate(0)
        package = DDPackage(n)
        state = VectorDD.from_bytes(package, sim.get_constructed_dd().to_bytes())
        package.inc_ref_vec(state)
        vals = [
            package.expectation_value(package.from_operation(term[0]), state)
            for term in obs
        ]
        package.dec_ref_vec(state)
    elif mode == "qulacs":
        state = QuantumState(n)
        circ.update_quantum_state(state)
        vals = [term.get_expectation_value(state) for term in obs]
    else:
        result = sim.run(circ, shots=1).result()
        if not result.success:
            raise ValueError(result.status)
        vals = [result.data(0)[str(q)] for q in probes]
    print(time.perf_counter() - start, 0, *vals)


def measured(mode, n, inputs, reference):
    import psutil

    timeout = float(os.environ.get("RANDOM_LOCAL_TIMEOUT_S", "45"))
    rss_gib = float(os.environ.get("RANDOM_LOCAL_RSS_GIB", "2"))
    if mode == "stim":
        return ["unsupported_non_clifford", "", "", "", "", ""]
    if (
        mode in ("dense", "qulacs", "aer-dense")
        and (1 << n) * (8 if mode == "dense" else 16) > rss_gib * GIB
    ):
        return [f"dense_state_exceeds_{rss_gib:g}GiB", "", "", "", "", ""]
    if mode in ("auto", "mps", "dense"):
        cmd = ["target/audit/release/random-local-wide", mode, str(inputs)]
    else:
        envname = {"qulacs": "qulacs-venv", "ddsim": "mqt-ising"}.get(mode, "qedc-env")
        cmd = [f"target/{envname}/bin/python", __file__, "--worker", mode, str(n)]
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    start = time.perf_counter()
    with (
        (BASE / "worker.out").open("w") as out,
        (BASE / f"{mode}-{n}.err").open("w") as err,
    ):
        pid = os.posix_spawn(
            cmd[0],
            cmd,
            env,
            file_actions=[
                (os.POSIX_SPAWN_DUP2, out.fileno(), 1),
                (os.POSIX_SPAWN_DUP2, err.fileno(), 2),
            ],
        )
        child = psutil.Process(pid)
        stop = None
        while True:
            done, status, usage = os.wait4(pid, os.WNOHANG)
            if done:
                break
            try:
                rss = child.memory_info().rss
                if time.perf_counter() - start > timeout or rss > rss_gib * GIB:
                    stop = (
                        f"{timeout:g}s_limit"
                        if rss <= rss_gib * GIB
                        else f"{rss_gib:g}GiB_limit"
                    )
                    os.kill(pid, signal.SIGKILL)
                    _, status, usage = os.wait4(pid, 0)
                    break
            except (ProcessLookupError, psutil.NoSuchProcess):
                pass
            time.sleep(0.015)
    wall = time.perf_counter() - start
    if stop or status:
        return [
            stop or f"exit_{os.waitstatus_to_exitcode(status)}",
            "",
            wall,
            usage.ru_maxrss,
            "",
            "",
        ]
    fields = list(
        map(float, (BASE / "worker.out").read_text().splitlines()[-1].split())
    )
    elapsed, bond, *vals = fields
    assert len(vals) == 3
    error = max(abs(a - b) for a, b in zip(reference, vals))
    return [
        "passed" if error < 2e-5 else "incorrect",
        elapsed,
        wall,
        usage.ru_maxrss,
        int(bond) or "",
        error,
    ]


def build_native():
    import subprocess

    BASE.mkdir(parents=True, exist_ok=True)
    manifest = BASE / "Cargo.toml"
    manifest.write_text("""[package]
name = "random-local-wide"
version = "0.1.0"
edition = "2021"
[workspace]
[dependencies]
quantsim_core = { path = "../../crates/quantsim_core" }
nalgebra = "0.34.1"
num-complex = "0.4"
[[bin]]
name = "random-local-wide"
path = "../../docs/benchmarks/random-local-wide.rs"
""")
    subprocess.run(
        ["cargo", "build", "--release", "--manifest-path", str(manifest)],
        env=dict(os.environ, CARGO_TARGET_DIR="target/audit"),
        check=True,
    )


def main():
    BASE.mkdir(exist_ok=True)
    modes = os.environ.get("RANDOM_LOCAL_MODES", ",".join(MODES)).split(",")
    widths = map(
        int, os.environ.get("RANDOM_LOCAL_WIDTHS", "24,256,2048,10240,30000").split(",")
    )
    output = os.environ.get(
        "RANDOM_LOCAL_CSV", "docs/benchmarks/random-nonclifford-wide.csv"
    )
    with open(output, "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "qubits",
                "gates",
                "seed",
                "backend",
                "status",
                "compute_s",
                "process_s",
                "peak_rss_bytes",
                "max_bond",
                "max_abs_error",
            ]
        )
        for n in widths:
            rows = workload(n)
            inputs = BASE / f"{n}.txt"
            inputs.write_text("".join(f"{a} {b} {c}\n" for a, b, c in rows))
            reference = [expected(rows, q) for q in (0, n // 2, n - 1)]
            for mode in modes:
                result = measured(mode, n, inputs, reference)
                w.writerow([n, 3 * n - 1, SEED + n, mode, *result])
                f.flush()
                print(n, mode, *result, flush=True)


if __name__ == "__main__":
    if "--build" in sys.argv:
        build_native()
    elif "--worker" in sys.argv:
        external(sys.argv[2], int(sys.argv[3]))
    else:
        main()
