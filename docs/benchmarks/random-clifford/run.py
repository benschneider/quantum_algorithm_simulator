"""Sequential fresh-process measurements on macOS. Run with Python + psutil.

From repository root:
  target/qedc-env/bin/python docs/benchmarks/random-clifford/generate.py target/cliffwide 24 256 2048 10240 30000
  CARGO_TARGET_DIR=target/audit cargo build --release --manifest-path docs/benchmarks/random-clifford/Cargo.toml
  clang++ -std=c++20 -O3 -mcpu=native -I "$stim_src/src" docs/benchmarks/random-clifford/stim.cc "$stim_src/native-build/out/libstim.a" -o target/cliffwide/stim
  target/qedc-env/bin/python docs/benchmarks/random-clifford/run.py

Python backend environments are the same as the 24-qubit Ising benchmark.
Optional overrides: CLIFFORD_WIDTHS, CLIFFORD_METHODS (comma separated),
CLIFFORD_RSS_GIB, CLIFFORD_TIMEOUT_S and CLIFFORD_CSV.
One exploratory run per cell. compute_s starts with a parsed backend circuit
and includes simulator initialization, evolution, and eight Z expectations.
wall_s and process peak RSS include import, parsing, and circuit construction.
The 45-second wall watchdog and sampled 2-GiB RSS limit cover the entire child.
A stopped or skipped row has no completion time. Seed 53 fixes the operation
sequence at each width. Target layouts and engine setup are not amortized.
"""

import csv
import json
import os
from pathlib import Path
import signal
import time

import psutil

HERE = Path(__file__).resolve().parent
DATA = Path("target/cliffwide")
ENV = dict(
    os.environ,
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    RAYON_NUM_THREADS="1",
)
WIDTHS = tuple(
    map(int, os.environ.get("CLIFFORD_WIDTHS", "24,256,2048,10240,30000").split(","))
)
RSS_GIB = float(os.environ.get("CLIFFORD_RSS_GIB", 2))
TIMEOUT_S = float(os.environ.get("CLIFFORD_TIMEOUT_S", 45))
DENSE = {"qs-dense", "aer-dense", "qulacs"}
PYTHON = {"ddsim": "mqt-ising", "qulacs": "qulacs-venv"}
FIELDS = (
    "qubits",
    "gates",
    "seed",
    "method",
    "status",
    "compute_s",
    "wall_s",
    "peak_rss_bytes",
    "queries",
    "max_abs_error",
    "sha256",
    "reason",
)


def run(method, n, info):
    path = DATA / f"{n}.stim"
    if method == "stim":
        cmd = [str(DATA / "stim"), method, str(path), str(n)]
    elif method.startswith("qs-"):
        cmd = ["target/audit/release/random-clifford-bench", method, str(path), str(n)]
    else:
        cmd = [
            str(Path("target") / PYTHON.get(method, "qedc-env") / "bin/python"),
            str(HERE / "external.py"),
            method,
            str(path),
            str(n),
        ]
    start = time.monotonic()
    reason = ""
    with (DATA / "stdout").open("w") as stdout, (DATA / "stderr").open("w") as stderr:
        actions = [
            (os.POSIX_SPAWN_DUP2, stdout.fileno(), 1),
            (os.POSIX_SPAWN_DUP2, stderr.fileno(), 2),
        ]
        pid = os.posix_spawn(cmd[0], cmd, ENV, file_actions=actions)
        proc = psutil.Process(pid)
        while True:
            end, status, usage = os.wait4(pid, os.WNOHANG)
            if end:
                break
            try:
                if proc.memory_info().rss >= RSS_GIB * 1024**3:
                    reason = f"{RSS_GIB:g}-GiB RSS limit"
            except psutil.NoSuchProcess:
                continue
            if time.monotonic() - start >= TIMEOUT_S:
                reason = f"{TIMEOUT_S:g}-second process limit"
            if reason:
                try:
                    os.kill(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                _, status, usage = os.wait4(pid, 0)
                break
            time.sleep(0.015)
    wall = time.monotonic() - start
    if reason or status:
        diagnostic = (DATA / "stderr").read_text().splitlines()
        return dict(
            status="stopped" if reason else "error",
            reason=reason or (diagnostic[-1] if diagnostic else f"exit {status}"),
            peak_rss_bytes=usage.ru_maxrss,
            wall_s=wall,
        )
    seconds, values = (DATA / "stdout").read_text().strip().split(maxsplit=1)
    values = json.loads(values)
    assert len(values) == 8
    error = max(abs(x - y) for x, y in zip(values, info["expectations"]))
    assert error < 2e-5, (method, n, error)
    return dict(
        status="ok",
        compute_s=seconds,
        peak_rss_bytes=usage.ru_maxrss,
        wall_s=wall,
        queries=8,
        max_abs_error=error,
    )


def main():
    # Cases beyond a measured resource frontier are reported explicitly.
    frontier = {}
    methods = [
        "qs-auto",
        "stim",
        "aer-tab",
        "aer-mps",
        "ddsim",
        "qulacs",
        "aer-dense",
        "qs-dense",
        "qs-explicit-mps",
    ]
    if "CLIFFORD_METHODS" in os.environ:
        methods = os.environ["CLIFFORD_METHODS"].split(",")
    with Path(
        os.environ.get("CLIFFORD_CSV", "docs/benchmarks/random-clifford-wide.csv")
    ).open("w") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        for n in WIDTHS:
            info = json.loads((DATA / f"{n}.json").read_text())
            for method in methods:
                if (
                    method in DENSE
                    and (1 << n) * (8 if method == "qs-dense" else 16)
                    > RSS_GIB * 1024**3
                ):
                    result = dict(
                        status="skipped",
                        reason=f"dense state alone exceeds {RSS_GIB:g} GiB",
                    )
                elif method == "qs-explicit-mps":
                    result = dict(
                        status="unsupported",
                        reason="nonlocal random CX exceeds paired-site kernel geometry",
                    )
                elif method in frontier:
                    result = dict(status="skipped", reason=frontier[method])
                else:
                    result = run(method, n, info)
                    if result["status"] != "ok":
                        frontier[method] = f"{n}-qubit frontier: {result['reason']}"
                writer.writerow(
                    dict(
                        qubits=n,
                        gates=info["gates"],
                        seed=53,
                        sha256=info["sha256"],
                        method=method,
                        **result,
                    )
                )
                f.flush()
                print(n, method, result, flush=True)


if __name__ == "__main__":
    main()
