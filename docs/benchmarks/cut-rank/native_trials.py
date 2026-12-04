"""Replay capped public graph-phase amplitude lookups on macOS (before and after)."""

import argparse
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
import os
from pathlib import Path
import random
import signal
import struct
import subprocess
import sys
import tempfile
import time

from probe import HERE, ONE, graph, gate_lines, multiply
from run import ROOT, THREADS

TIMEOUT = 5
MIB = 1024**2


def fixtures():
    for n in (16, 22, 64, 128):
        for seed in (42, 159):
            for family in ("rank4", "matching", "random"):
                if n > 22 and family == "random" and (n != 128 or seed != 42):
                    continue
                phases_rng = random.Random(n + seed)
                phases = [int(phases_rng.random() < 0.75) for _ in range(n)]
                addresses = [0, 1, (1 << n) - 1, phases_rng.getrandbits(n)]
                rows = graph(n, family, seed)
                gates = gate_lines(rows, phases)
                for mixed in (0, 1, n // 2, n - 1, n) if family == "rank4" else (n,):
                    yield (
                        n,
                        seed,
                        family,
                        phases,
                        addresses,
                        gates[: len(gates) - n + mixed],
                        mixed,
                    )


def exact_partial(labels, phases, address, mixed):
    """Independent Walsh factorization over the fixture's two latent four-bit labels."""
    halves = []
    for side in range(2):
        terms = []
        for t in range(16):
            term = ONE
            for q in range(side * len(labels) // 2, (side + 1) * len(labels) // 2):
                bit = address >> q & 1
                # The selected path bit is fixed on every wire before its final H.
                if q >= mixed and bit == 0:
                    continue
                sign = (-1) ** (
                    ((t & labels[q]).bit_count() + (bit if q < mixed else 0)) % 2
                )
                poly = list(ONE) if q < mixed else [0] * 4
                poly[phases[q]] += sign
                term = multiply(term, poly)
            terms.append(term)
        halves.append(terms)
    coefficients = [0] * 4
    for i, a in enumerate(halves[0]):
        for j, b in enumerate(halves[1]):
            sign = (-1) ** ((i & j).bit_count() % 2)
            for k, value in enumerate(multiply(a, b)):
                coefficients[k] += sign * value
    assert all(v % 16 == 0 for v in coefficients)
    return tuple(v // 16 for v in coefficients)


def to_complex(coefficients, hadamards):
    with localcontext() as ctx:
        ctx.prec = 140
        a, b, c, d = map(Decimal, coefficients)
        root = Decimal(2).sqrt()
        scale = Decimal(2) ** (hadamards // 2) * (root if hadamards % 2 else 1)
        return complex((a + (b - d) / root) / scale, (c + (b + d) / root) / scale)


def dense_reference(n, gates, addresses):
    from qulacs import QuantumCircuit, QuantumState

    circuit = QuantumCircuit(n)
    for gate in gates:
        op, *wires = gate.split()
        getattr(circuit, f"add_{op}_gate")(*map(int, wires))
    state = QuantumState(n)
    circuit.update_quantum_state(state)
    return [state.get_amplitude(x) for x in addresses]


def oracle(n, seed, family, phases, gates, mixed, addresses):
    if family == "rank4":
        rng = random.Random(seed)
        labels = [rng.randrange(1, 16) for _ in range(n)]
        coeffs = [exact_partial(labels, phases, x, mixed) for x in addresses]
        values = [to_complex(v, n + mixed) for v in coeffs]
        if n <= 22:
            dense = dense_reference(n, gates, addresses)
            for x, y in zip(values, dense):
                assert abs(x - y) <= (
                    1e-11 * abs(x) if x else 1e-15 * max(map(abs, values))
                )
        return values, coeffs
    if n <= 22:
        return dense_reference(n, gates, addresses), None
    if family == "matching":
        coeffs = []
        for x in addresses:
            product = ONE
            for i in range(n // 2):
                j = i + n // 2
                pair = [0] * 4
                for a in (0, 1):
                    for b in (0, 1):
                        power = phases[i] * a + phases[j] * b
                        sign = (-1) ** (
                            (a * b + a * (x >> i & 1) + b * (x >> j & 1)) % 2
                        )
                        pair[power] += sign
                product = multiply(product, pair)
            coeffs.append(product)
        return [to_complex(v, 2 * n) for v in coeffs], coeffs
    return None, None


def run_one(exe, n, gates, indices, out):
    out.unlink(missing_ok=True)
    env = {**os.environ, **THREADS}
    with subprocess.Popen(
        [exe, str(n), gates, indices, out],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
    ) as child:
        begin = time.monotonic()
        timed_out = False
        while True:
            pid, status, usage = os.wait4(child.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic() - begin >= TIMEOUT:
                child.kill()
                _, status, usage = os.wait4(child.pid, 0)
                timed_out = True
                break
            time.sleep(0.002)
        child.returncode = os.waitstatus_to_exitcode(status)
        elapsed = 1e3 * (time.monotonic() - begin)
        rss = usage.ru_maxrss / MIB
        if rss > 256:
            raise RuntimeError(f"peak RSS exceeded the guard: {rss:.2f} MiB")
        stdout, stderr = child.stdout.read().strip(), child.stderr.read().strip()
        if timed_out and child.returncode == -signal.SIGKILL:
            return "timeout", "", "", elapsed, rss, None
        if child.returncode in (86, 87):
            return (
                ("heap guard" if child.returncode == 86 else "RSS guard"),
                "",
                "",
                elapsed,
                rss,
                None,
            )
        if child.returncode:
            raise RuntimeError(f"{exe} failed ({child.returncode}): {stderr}")
        route, ms = stdout.split(",")
        return "ok", route, float(ms), elapsed, rss, out.read_bytes()


def run(executables, dest, repeats, witness):
    if sys.platform != "darwin":
        raise RuntimeError("this harness uses the macOS gate-dominance heap/RSS guard")
    for exe in executables.values():
        limit = subprocess.check_output([exe, "--heap-cap"], text=True, timeout=TIMEOUT)
        if int(limit) != 256 * MIB:
            raise ValueError(f"expected 256 MiB allocator guard in {exe}")
    evidence = []
    fields = "wires seed family mixed_h gates queries trial build status route api_ms process_ms peak_mib max_abs max_relative nonzero_oracle amplitude_sha256".split()
    with tempfile.TemporaryDirectory() as d, dest.open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(fields)
        root = Path(d)
        gates, indices, output = (root / k for k in ("gates", "indices", "amps"))
        for n, seed, family, phases, addresses, operations, mixed in fixtures():
            gates.write_text("\n".join(operations))
            indices.write_text("\n".join(map(str, addresses)))
            expected, coeffs = oracle(
                n, seed, family, phases, operations, mixed, addresses
            )
            hashes = {}
            for trial in range(repeats):
                order = list(executables.items())
                if (trial + mixed + seed) % 2:
                    order.reverse()
                for name, exe in order:
                    status, route, ms, wall, rss, data = run_one(
                        exe, n, gates, indices, output
                    )
                    if (name, n, seed, family, mixed) == (
                        "after",
                        128,
                        42,
                        "rank4",
                        128,
                    ):
                        assert (status, route) == ("ok", "CutRank"), (status, route)
                    absolute = relative = digest = ""
                    if data is not None:
                        assert len(data) == 16 * len(addresses)
                        digest = hashlib.sha256(data).hexdigest()
                        assert hashes.setdefault(name, digest) == digest
                        vals = [
                            complex(a, b) for a, b in struct.iter_unpack("<dd", data)
                        ]
                        assert all(math.isfinite(abs(v)) for v in vals)
                        if route == "CutRank" and coeffs is not None:
                            assert all(
                                z == 0j for c, z in zip(coeffs, vals) if not any(c)
                            )
                        if expected is not None:
                            errors = [abs(x - y) for x, y in zip(vals, expected)]
                            absolute = max(errors)
                            relative = max(
                                (e / abs(y) for e, y in zip(errors, expected) if y),
                                default=0.0,
                            )
                            assert all(
                                (
                                    e <= 1e-11 * abs(y)
                                    if y
                                    else e <= 1e-15 * max(map(abs, expected))
                                )
                                for e, y in zip(errors, expected)
                            ), (n, seed, family, mixed, name, vals, expected)
                        if (
                            witness
                            and trial == 0
                            and (name, n, seed, family) == ("after", 128, 42, "rank4")
                        ):
                            for x, c, y, z in zip(addresses, coeffs, expected, vals):
                                evidence.append(
                                    [
                                        n,
                                        seed,
                                        mixed,
                                        hex(x),
                                        *c,
                                        n + mixed,
                                        y.real,
                                        y.imag,
                                        z.real,
                                        z.imag,
                                        route,
                                    ]
                                )
                    writer.writerow(
                        [
                            n,
                            seed,
                            family,
                            mixed,
                            len(operations),
                            len(addresses),
                            trial + 1,
                            name,
                            status,
                            route,
                            ms,
                            round(wall, 3),
                            round(rss, 4),
                            absolute,
                            relative,
                            sum(v != 0 for v in expected)
                            if expected is not None
                            else "",
                            digest,
                        ]
                    )
                    file.flush()

    if witness:
        with witness.open("w", newline="") as file:
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow(
                "wires seed mixed_h basis_hex c0 c1 c2 c3 sqrt2_denominator_exponent oracle_re oracle_im public_re public_im route".split()
            )
            writer.writerows(evidence)


def build_guarded(folder):
    folder.mkdir(parents=True, exist_ok=True)
    manifest = ROOT / "crates/quantsim_core/Cargo.toml"
    target = folder.resolve() / "target"
    result = subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--locked",
            "--offline",
            "--lib",
            "--features",
            "quadratic-stabilizer-index",
            "--message-format=json-render-diagnostics",
            "--manifest-path",
            manifest,
            "--target-dir",
            target,
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    artifacts = [json.loads(line) for line in result.stdout.splitlines()]
    rlibs = {
        a["target"]["name"]: path
        for a in artifacts
        if a["reason"] == "compiler-artifact"
        for path in a["filenames"]
        if path.endswith(".rlib")
    }
    subprocess.run(
        [
            "rustc",
            "--edition=2021",
            "-C",
            "opt-level=3",
            "--cfg",
            "bounded",
            HERE / "lookup.rs",
            "-L",
            f"dependency={target}/release/deps",
            "--extern",
            f"quantsim_core={rlibs['quantsim_core']}",
            "--extern",
            f"libc={rlibs['libc']}",
            "-o",
            folder / "worker",
        ],
        check=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--build", type=Path, help="build a guarded worker from this checkout into DIR"
    )
    parser.add_argument("--before", type=Path)
    parser.add_argument("--after", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--witness", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.build:
        build_guarded(args.build)
        return
    exes = {
        k: v.resolve()
        for k, v in (("before", args.before), ("after", args.after))
        if v is not None
    }
    if not exes or args.output is None or args.repeats < 1:
        parser.error("supply worker(s), an output CSV, and a positive repeat count")
    run(exes, args.output, args.repeats, args.witness)


if __name__ == "__main__":
    main()
