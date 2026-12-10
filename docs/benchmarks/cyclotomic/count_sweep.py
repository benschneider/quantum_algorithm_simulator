"""Compare the phase counter and public Rust amplitude query against dense complex128.

Build once: cargo build --release -p quantsim_core --example phase_count_lookup
Run from the repository root with a NumPy-enabled Python interpreter.
"""
import argparse
import collections
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import signal
import random
import statistics
import subprocess
import sys
import tempfile
import time

import numpy as np

from phase_count import FACTOR_LIMIT_REASON

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LAYOUTS = ("disjoint", "ladder", "shuffled")


def edges_for(width, layout, seed):
    """All graphs are simple, cubic and have precisely 3n/2 edges."""
    if width % 4 or width < 8:
        raise ValueError("widths must be multiples of four, starting at eight")
    if layout == "disjoint":
        edges = [(a, b) for base in range(0, width, 4)
                 for a in range(base, base + 4) for b in range(a + 1, base + 4)]
    elif layout == "ladder":
        half = width // 2
        edges = [(base + a, base + (a + 1) % half)
                 for base in [0, half] for a in range(half)]
        edges.extend((a, a + half) for a in range(half))
    elif layout == "shuffled":
        rng = random.Random(seed)
        ring = list(range(width))
        rng.shuffle(ring)
        edges = list(zip(ring, ring[1:] + ring[:1]))
        existing = {tuple(sorted(e)) for e in edges}
        while True:
            rng.shuffle(ring)
            extra = list(zip(ring[::2], ring[1::2]))
            if all(tuple(sorted(e)) not in existing for e in extra):
                edges.extend(extra)
                break
    else:
        raise ValueError(layout)
    edges = sorted(tuple(sorted(e)) for e in edges)
    assert len(set(edges)) == 3 * width // 2
    assert collections.Counter(q for e in edges for q in e) == {q: 3 for q in range(width)}
    # The three-gate gadgets commute, so give all topologies the same scheduler.
    random.Random(seed + 1).shuffle(edges)
    return edges


def fixture(width, layout, seed):
    h = [{"id": "H", "qubits": [q]} for q in range(width)]
    steps = [h]
    for q, t in edges_for(width, layout, seed):
        cx = [{"id": "CX", "qubits": [q, t]}]
        steps.extend([cx, [{"id": "ZPow", "qubits": [t], "params": [0.25]}], cx])
    steps.append(h)
    return {"num_qubits": width, "steps": steps}


def requested(width, seed, count, query_set):
    if count < 4 or count > 1 << width:
        raise ValueError("choose between 4 and 2^width addresses")
    masks = [15 << i for i in range(0, width, 4)]
    if query_set == "supported":
        if count > 1 << (width - len(masks)):
            raise ValueError("requested more unique words than the common symmetry sector")
        def accept(word):
            return all((word & mask).bit_count() % 2 == 0 for mask in masks)
    else:
        def accept(word):
            return True
    words = [x for x in (0, 1, 3, (1 << width) - 1) if accept(x)]
    rng = random.Random(seed)
    while len(words) < count:
        word = rng.randrange(1 << width)
        if accept(word) and word not in words:
            words.append(word)
    return words


def dense_reference(circuit, words):
    """Gate-by-gate Schrödinger evolution; q0 is the least significant wire."""
    n = circuit["num_qubits"]
    state = np.zeros((2,) * n, dtype=np.complex128)
    state.flat[0] = 1.0
    for step in circuit["steps"]:
        for op in step:
            targets = [n - 1 - q for q in op["qubits"]]
            lanes = np.moveaxis(state, targets, range(len(targets)))
            if op["id"] == "H":
                a, b = lanes[0].copy(), lanes[1].copy()
                lanes[0] = (a + b) / math.sqrt(2)
                lanes[1] = (a - b) / math.sqrt(2)
            elif op["id"] == "ZPow":
                lanes[1] *= np.exp(1j * math.pi * op["params"][0])
            elif op["id"] == "CX":
                lanes[1, 0], lanes[1, 1] = lanes[1, 1].copy(), lanes[1, 0].copy()
            else:
                raise ValueError(op)
    return state.ravel()[words]


def timed_worker(cmd, *, limit_mib=None, timeout=120):
    env = dict(os.environ, RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    if limit_mib is not None:
        import psutil
    start = time.monotonic()
    with tempfile.TemporaryFile(mode="w+") as out, tempfile.TemporaryFile(mode="w+") as err:
        with subprocess.Popen(list(map(str, cmd)), env=env, stdout=out, stderr=err) as proc:
            stop = None
            kill_sent = False
            watcher = psutil.Process(proc.pid) if limit_mib is not None else None
            while True:
                pid, status, usage = os.wait4(proc.pid, os.WNOHANG)
                if pid:
                    proc.returncode = os.waitstatus_to_exitcode(status)
                    break
                if stop is None and watcher is not None:
                    try:
                        if watcher.memory_info().rss >= (limit_mib - 128) * 2**20:
                            stop = "RSS watchdog"
                    except psutil.NoSuchProcess:
                        pass
                if stop is None and time.monotonic() - start > timeout:
                    stop = "timeout"
                if stop is not None and not kill_sent:
                    try:
                        os.kill(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    kill_sent = True
                time.sleep(0.001)
            wall = time.monotonic() - start
            out.seek(0)
            err.seek(0)
            if stop is not None:
                result = {"status": stop}
            elif proc.returncode and limit_mib is not None:
                diagnostic = err.read().strip()
                if diagnostic:
                    print(diagnostic, file=sys.stderr)
                # Tracebacks can include local files and temporary directories.
                width_limit = f"ValueError: {FACTOR_LIMIT_REASON}"
                reason = width_limit if diagnostic.splitlines()[-1:] == [width_limit] else "worker failed"
                result = {"status": "declined or failed", "exit": proc.returncode, "error": reason}
            elif proc.returncode:
                raise RuntimeError(err.read() + out.read())
            else:
                result = json.load(out)
    result["wall_seconds"] = wall
    result["peak_mib"] = usage.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)
    if limit_mib is not None and result["peak_mib"] >= limit_mib:
        raise MemoryError(("process RSS cap exceeded", result["peak_mib"], cmd))
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--widths", nargs="+", type=int, default=[8, 12, 16, 20])
    cli.add_argument("--queries", type=int, default=16)
    cli.add_argument("--query-set", choices=["mixed", "supported"], default="mixed")
    cli.add_argument("--trials", type=int, default=3)
    cli.add_argument("--seed", type=int, default=311)
    routes = ["public", "count", "complex", "count-quotient", "complex-quotient"]
    cli.add_argument("--routes", nargs="+", choices=routes, default=routes)
    cli.add_argument("--public", type=Path, default=ROOT / "target/release/examples/phase_count_lookup")
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    if max(args.widths) > 20 or args.trials < 1:
        cli.error("dense reference sweep supports widths up to 20 and requires at least one trial")
    report = {"seed": args.seed, "platform": platform.platform(), "machine": platform.machine(),
              "query_set": args.query_set, "python": platform.python_version(), "numpy": np.__version__, "cases": []}
    with tempfile.TemporaryDirectory() as temp:
        circuit_path, words_path = (Path(temp) / name for name in ("circuit.json", "words.json"))
        for n in args.widths:
            words = requested(n, args.seed + n, args.queries, args.query_set)
            words_path.write_text(json.dumps(words))
            for layout in LAYOUTS:
                circ = fixture(n, layout, args.seed)
                circuit_path.write_text(json.dumps(circ))
                ref = dense_reference(circ, words)
                row = {"wires": n, "layout": layout, "gates": sum(map(len, circ["steps"])),
                       "sha256": hashlib.sha256(circuit_path.read_bytes()).hexdigest(),
                       "addresses": words, "reference": [[z.real, z.imag] for z in ref], "runs": []}
                # Complementing every bit of a connected component leaves its
                # parity phases invariant. Odd output parity on it cancels exactly.
                chunks = [15 << q for q in range(0, n, 4)] if layout == "disjoint" else [(1 << n) - 1]
                forbidden = [i for i, word in enumerate(words)
                             if any((mask & word).bit_count() % 2 for mask in chunks)]
                row["symmetry_forbidden_indices"] = forbidden
                for trial in range(args.trials):
                    routes = args.routes if trial % 2 == 0 else list(reversed(args.routes))
                    for route in routes:
                        cmd = [args.public] if route == "public" else [sys.executable, HERE / "phase_count.py"]
                        opts = []
                        if route.startswith("complex"):
                            opts.append("--complex")
                        if route.endswith("-quotient"):
                            opts.append("--quotient")
                        obs = timed_worker(cmd + [circuit_path, words_path] + opts)
                        vals = np.asarray(obs.pop("amplitudes"), dtype=np.float64)
                        assert vals.shape == (len(words), 2)
                        errors = abs(vals[:, 0] + 1j * vals[:, 1] - ref)
                        err = float(np.max(errors))
                        if not np.isfinite(err) or err > (2e-6 if route == "public" else 2e-13):
                            raise ValueError((n, layout, route, err))
                        zero_residual = float(np.max(np.hypot(vals[forbidden, 0], vals[forbidden, 1]), initial=0))
                        if (route.startswith("count") or route.endswith("-quotient")) and zero_residual != 0:
                            raise ValueError((n, layout, "exact zero residual", zero_residual))
                        row["runs"].append(dict(obs, trial=trial, route=route, max_abs_error=err,
                                                max_forbidden_residual=zero_residual))
                for route in args.routes:
                    runs = [r for r in row["runs"] if r["route"] == route]
                    print(n, layout, route, runs[0]["method"],
                          f"{1000 * statistics.median(r['seconds'] for r in runs):.3f} ms",
                          f"{max(r['peak_mib'] for r in runs):.1f} MiB",
                          f"max error {max(r['max_abs_error'] for r in runs):.2g}", flush=True)
                report["cases"].append(row)
                args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
