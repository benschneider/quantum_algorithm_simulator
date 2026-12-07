"""Paired native timings and an independent Qulacs complex-amplitude oracle."""

import csv
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
THREADS = dict(
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    RAYON_NUM_THREADS="1",
    QULACS_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
)
os.environ.update(THREADS)
PROBES = 256
TRIALS = 5
SEEDS = (53, 197)
WIDTHS = (16, 18, 22)
EXPECTED_ROUTE = {
    "terminal": "CliffordDiagonal",
    "interference": "CliffordDiagonal",
    "mixed": "Grouped",
}
CASES = tuple(EXPECTED_ROUTE)


def fixture(n, seed, case):
    # n/2 independent Bell pairs across the middle cut. A connected local
    # Clifford on the left half and H on the right keep all Schmidt values equal.
    rng = random.Random(seed + n)
    left = list(range(n // 2))
    right = list(range(n // 2, n))
    rng.shuffle(left)
    rng.shuffle(right)
    ops = [f"H {q}" for q in left]
    ops += [f"CX {a} {b}" for a, b in zip(left, right)]
    ops += [f"CX {a} {b}" for a, b in zip(left, left[1:])]
    ops += [f"H {q}" for q in right]
    ops += [f"T {q}" for q in left[::2]]
    if case == "interference":
        ops.append(f"H {left[0]}")
    elif case == "mixed":
        for _ in range(5):
            wires = list(range(n))
            rng.shuffle(wires)
            for q in wires:
                for gate in ("Ry", "Rz"):
                    ops.append(f"{gate} {q} {rng.uniform(-2.5, 2.5):.10g}")
            ops += [f"CX {a} {b}" for a, b in zip(wires[::2], wires[1::2])]
    return ops


def qulacs_worker(n, path, probes, dest):
    import numpy as np
    from qulacs import QuantumCircuit, QuantumState

    circuit = QuantumCircuit(n)
    for line in Path(path).read_text().splitlines():
        op, q, *args = line.split()
        q = int(q)
        if op in ("CX", "CNOT"):
            circuit.add_CNOT_gate(q, int(args[0]))
        elif op == "SWAP":
            circuit.add_SWAP_gate(q, int(args[0]))
        elif op in ("H", "T", "X"):
            getattr(circuit, f"add_{op}_gate")(q)
        else:
            # Qulacs Ry/Rz and the public Rust gates use opposite angle signs.
            getattr(circuit, f"add_{op.upper()}_gate")(q, -float(np.float32(args[0])))
    indices = (
        range(1 << n)
        if probes == "all"
        else [int(i) for i in Path(probes).read_text().splitlines()]
    )
    start = time.perf_counter_ns()
    state = QuantumState(n)
    circuit.update_quantum_state(state)
    evolved = time.perf_counter_ns()
    amps = [state.get_amplitude(i) for i in indices]
    end = time.perf_counter_ns()
    np.asarray(amps, dtype="<c16").tofile(dest)
    print(f"Qulacs,{(evolved - start) / 1e6:.6f},{(end - evolved) / 1e6:.6f}")


def build(folder, source=HERE / "worker.rs", extra_crates=(), *, rustc_args=()):
    manifest = ROOT / "crates/quantsim_core/Cargo.toml"
    build = ROOT / "crates/quantsim_core/target"
    artifacts = subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--locked",
            "--offline",
            "--message-format=json-render-diagnostics",
            "--features",
            "quadratic-stabilizer-index",
            "--lib",
            "--manifest-path",
            manifest,
            "--target-dir",
            build,
        ],
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    externs = {}
    for line in artifacts.stdout.splitlines():
        data = json.loads(line)
        if data["reason"] == "compiler-artifact":
            for path in data["filenames"]:
                if path.endswith(".rlib"):
                    externs[data["target"]["name"]] = path
    binary = folder / "worker"
    subprocess.run(
        [
            "rustc",
            "--edition=2021",
            "-C",
            "opt-level=3",
            *rustc_args,
            source,
            "-L",
            f"dependency={build}/release/deps",
            "--extern",
            f"quantsim_core={build}/release/libquantsim_core.rlib",
            *(
                arg
                for name in extra_crates
                for arg in ("--extern", f"{name}={externs[name]}")
            ),
            "-o",
            binary,
        ],
        check=True,
    )
    return binary


def limits(count):
    return {key: str(count) for key in THREADS}


def measured(args, cap):
    env = dict(os.environ, **limits(cap))
    start = time.perf_counter()
    with subprocess.Popen(list(map(str, args)), env=env, stdout=subprocess.PIPE, text=True) as p:
        _, status, usage = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
        elapsed = time.perf_counter() - start
        if p.returncode:
            raise RuntimeError(f"benchmark failed: {args}, exit {p.returncode}")
        fields = p.stdout.read().strip().split(",")
    cpu = (usage.ru_utime + usage.ru_stime) / elapsed
    rss = usage.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)
    return fields, cpu, rss


def run_worker(program, args):
    with subprocess.Popen(
        [*program, *map(str, args)], stdout=subprocess.PIPE, text=True
    ) as p:
        _, status, usage = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
        if p.returncode:
            raise RuntimeError(f"{program} failed with status {p.returncode}")
        route, evolve, readout = p.stdout.read().strip().split(",")
    rss = usage.ru_maxrss / (1048576 if sys.platform == "darwin" else 1024)
    return route, float(evolve), float(readout), rss


def check_contracts(check_guide=False):
    n, seed = min(WIDTHS), SEEDS[0]
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        # Have Cargo resolve the worker's full dependency graph on each target.
        # A standalone rustc invocation can miss transitive build artifacts on CI.
        core = ROOT / "crates/quantsim_core"
        (folder / "Cargo.toml").write_text(
            '[package]\nname = "mixed-route-check"\nversion = "0.0.0"\nedition = "2021"\n'
            '[lib]\npath = "guide.rs"\n'
            '[[bin]]\nname = "mixed-route-check"\n'
            f'path = {json.dumps(str(HERE / "worker.rs"))}\n'
            '[dependencies]\nquantsim_core = { path = '
            + json.dumps(str(core))
            + ', features = ["quadratic-stabilizer-index"] }\n'
        )
        guide = json.dumps(str(HERE.parent / "solver-selection.md"))
        (folder / "guide.rs").write_text(f'#![doc = include_str!({guide})]\n')
        shutil.copyfile(core / "Cargo.lock", folder / "Cargo.lock")
        target = core / "target"
        options = ["--release", "--offline", "--manifest-path", folder / "Cargo.toml",
                   "--target-dir", target]
        if check_guide:
            subprocess.run(["cargo", "test", "--doc", *options], check=True)
            return
        subprocess.run(["cargo", "build", "--bin", "mixed-route-check", *options], check=True)
        worker = target / "release/mixed-route-check"
        circuit, probes = folder / "circuit", folder / "addresses"
        probes.write_text("0\n")
        for case in CASES:
            circuit.write_text("\n".join(fixture(n, seed, case)))
            route, *_ = run_worker([worker], [n, circuit, probes, folder / "out"])
            assert route == EXPECTED_ROUTE[case], (n, seed, case, route)
            print(f"{case}: {route}")


def main(output_dir):
    import numpy as np

    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        engines = {
            "Quantsim": [str(build(folder))],
            "Qulacs": [sys.executable, __file__, "worker"],
        }
        trials, checks, cases = [], [], []
        for n in WIDTHS:
            sample = random.Random(737 + n).sample(range(1, (1 << n) - 1), PROBES - 2)
            probes = folder / f"{n}.addresses"
            probes.write_text("\n".join(map(str, [0, (1 << n) - 1, *sample])))
            # At the full editor compact threshold use one seed to bound replay time.
            for seed in SEEDS[:1] if n == max(WIDTHS) else SEEDS:
                for case in CASES:
                    ops = fixture(n, seed, case)
                    circuit = folder / f"{n}-{seed}-{case}.gates"
                    circuit.write_text("\n".join(ops))
                    cases.append((n, seed, case, len(ops), circuit, probes))
                    # Check all complex amplitudes at 16 wires and selected
                    # addresses at larger widths, outside every timed trial.
                    full = n == min(WIDTHS)
                    for engine, program in engines.items():
                        route, *_ = run_worker(
                            program,
                            [n, circuit, "all" if full else probes, folder / engine],
                        )
                        if engine == "Quantsim":
                            assert route == EXPECTED_ROUTE[case], (n, seed, case, route)
                    a, b = (np.fromfile(folder / e, dtype="<c16") for e in engines)
                    assert a.size == b.size == (2**n if full else PROBES)
                    error = max(abs(a - b))
                    assert error < 1e-7 and np.all(np.isfinite(a)), (
                        n,
                        seed,
                        case,
                        error,
                    )
                    rank = ""
                    if full:
                        s = np.linalg.svd(
                            b.reshape(1 << (n // 2), -1), compute_uv=False
                        )
                        rank = int(np.count_nonzero(s > 1e-10))
                        assert rank == 1 << (n // 2), (case, rank)
                    checks.append((n, seed, case, a.size, f"{error:.6g}", rank))
        for trial in range(TRIALS):
            order = cases.copy()
            random.Random(953 + trial).shuffle(order)
            for n, seed, case, gates, circuit, probes in order:
                pair = list(engines)
                if (trial + CASES.index(case) + SEEDS.index(seed)) % 2:
                    pair.reverse()
                for engine in pair:
                    dest = folder / engine
                    route, evolve, readout, rss = run_worker(
                        engines[engine], [n, circuit, probes, dest]
                    )
                    trials.append(
                        (
                            n,
                            seed,
                            case,
                            gates,
                            trial + 1,
                            engine,
                            route,
                            evolve,
                            readout,
                            round(evolve + readout, 6),
                            round(rss, 3),
                        )
                    )
                a, b = (np.fromfile(folder / e, dtype="<c16") for e in engines)
                assert a.size == b.size == PROBES and np.max(np.abs(a - b)) < 1e-7
        for name, headers, rows in [
            (
                "trials",
                "qubits seed case gates trial engine route evolve_ms readout_ms total_ms peak_mib",
                trials,
            ),
            (
                "checks",
                "qubits seed case amplitudes max_complex_error middle_cut_rank",
                checks,
            ),
        ]:
            with (output_dir / f"{name}.csv").open("w", newline="") as f:
                writer = csv.writer(f, lineterminator="\n")
                writer.writerow(headers.split())
                writer.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1:2] == ["worker"]:
        qulacs_worker(int(sys.argv[2]), *sys.argv[3:])
    elif sys.argv[1:] == ["--check-routes"]:
        check_contracts()
    elif sys.argv[1:] == ["--check-guide"]:
        check_contracts(check_guide=True)
    else:
        main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "current")
