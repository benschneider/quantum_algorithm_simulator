"""Independently contract Aer's saved MPS in scaled form for the shared-control fixtures."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import resource
import runpy
import sys
import time

import numpy as np
from aer_mps import run
from worker import check_amplitudes, check_samples, read_fixture


def probe_bits(probes, n):
    packed = b"".join(word.to_bytes((n + 7) // 8, "little") for word, _, _ in probes)
    rows = np.frombuffer(packed, dtype=np.uint8).reshape(len(probes), -1)
    return np.unpackbits(rows, axis=1, bitorder="little")[:, :n]


def scaled_contraction(mps, bits):
    sites, bonds = mps
    partial = np.ones((bits.shape[0], 1), dtype=np.complex128)
    exponents = np.zeros(bits.shape[0], dtype=np.int64)
    for q, (zero, one) in enumerate(sites):
        selected = bits[:, q].astype(bool)
        new = np.empty((len(exponents), zero.shape[1]), dtype=np.complex128)
        new[~selected] = partial[~selected] @ zero
        new[selected] = partial[selected] @ one
        if q < len(bonds):
            new *= bonds[q]

        # Renormalize each probe's vector independently. Negative exponents
        # accumulate even when a nonzero cancellation residual is tiny.
        peak = np.maximum(abs(new.real), abs(new.imag)).max(axis=1)
        shifts = np.frexp(peak)[1]
        np.ldexp(new.real, -shifts[:, None], out=new.real)
        np.ldexp(new.imag, -shifts[:, None], out=new.imag)
        exponents += shifts
        partial = new
    return partial[:, 0], exponents


def exact_reference(signs, edges, targets, bits):
    # Applying H to an independent target contributes (1+i^p)/sqrt(2).
    # Fix the exterior bits, then evaluate each two-term sum in eighth turns.
    n = len(signs)
    target = np.array(targets)
    is_target = np.zeros(n, dtype=bool)
    is_target[target] = True
    phases = 2 * (bits[:, target] + np.array(signs, dtype=np.uint8)[target])
    angle = 4 * (bits[:, ~is_target] @ np.array(signs, dtype=np.int64)[~is_target])
    slot = dict(zip(targets, range(len(targets))))
    for a, b, turn in edges:
        if is_target[a] and is_target[b]:
            raise ValueError("oracle requires independent terminal Hadamards")
        if is_target[a]:
            phases[:, slot[a]] += turn * bits[:, b]
        elif is_target[b]:
            phases[:, slot[b]] += turn * bits[:, a]
        else:
            angle += (2 * turn) * (bits[:, a] * bits[:, b])
    phases %= 4
    angle += (phases == 1).sum(axis=1) - (phases == 3).sum(axis=1)
    # For a forbidden target pattern, the same exterior bits also admit an
    # occupied pattern. Its squared magnitude sets a local leakage scale.
    free = n - (phases % 2 == 0).sum(axis=1)
    return (phases != 2).all(axis=1), free, angle % 8


def verify_scaled(probes, bits, mps, signs, edges, targets):
    start = time.perf_counter()
    mantissas, exponents = scaled_contraction(mps, bits)
    elapsed = time.perf_counter() - start
    support, free, angle = exact_reference(signs, edges, targets, bits)
    assert np.array_equal(support, [occupied for _, _, occupied in probes])
    assert np.isfinite(mantissas).all()
    errors, phase_errors, log_probability_errors, leakage = [], [], [], []
    exact_zeros = 0
    for z, e, occupied, k, turn in zip(mantissas, exponents, support, free, angle):
        if z == 0:
            assert not occupied, "scaled Aer contraction returned zero on support"
            exact_zeros += 1
            continue
        log_ratio = math.log2(abs(z)) + 0.5 * (2 * int(e) + int(k))
        if occupied:
            # Normalize to the analytic magnitude before comparison. Comparing
            # unit phase and log scale separately makes errors observable past f64 underflow.
            ratio = math.exp2(log_ratio)
            delta = math.remainder(
                math.atan2(z.imag, z.real) - int(turn) * math.pi / 4, math.tau
            )
            errors.append(abs(ratio * complex(math.cos(delta), math.sin(delta)) - 1))
            phase_errors.append(abs(delta))
            log_probability_errors.append(abs(2 * log_ratio))
        else:
            leakage.append(log_ratio)
    relative = max(errors)
    worst_leakage = max(leakage, default=-math.inf)
    return {
        "scaled_lookup_s": elapsed,
        "occupied": int(support.sum()),
        "forbidden": int((~support).sum()),
        "forbidden_exact_zeros": exact_zeros,
        "max_occupied_complex_relative": relative,
        "max_phase_error_radians": max(phase_errors),
        "max_log2_probability_error": max(log_probability_errors),
        "max_forbidden_log2_relative": worst_leakage if leakage else None,
        "scaled_ok": relative <= 1e-7 and worst_leakage <= math.log2(1e-7),
    }


def measure(fixture):
    n, signs, edges, targets, probes, shots, seed = read_fixture(fixture)
    addresses = [x for x, _, _ in probes]
    # For widths above 64 the normal timing includes the ordinary binary64
    # MPS contraction. Retain that same MPS for a separate verification pass.
    ordinary_s, amps, counts, mps = run(
        n, signs, edges, targets, addresses, shots, seed, return_mps=True
    )
    peak_before_check = resource.getrusage(
        resource.RUSAGE_SELF
    ).ru_maxrss  # bytes on macOS
    scaled, relative, ok = check_amplitudes(probes, amps)
    checked, forbidden, max_z = check_samples(n, signs, edges, targets, counts)
    row = dict(
        ordinary_compute_s=ordinary_s,
        ordinary_peak_rss_bytes=peak_before_check,
        ordinary_max_scaled_error=scaled,
        ordinary_max_occupied_relative=relative,
        representable=sum(1 for _, ref, keep in probes if keep and ref),
        shots_checked=checked,
        forbidden_shots=forbidden,
        max_bias_z=max_z,
    )
    row.update(verify_scaled(probes, probe_bits(probes, n), mps, signs, edges, targets))
    passes = ok and checked == shots and forbidden == 0 and row["scaled_ok"]
    row["status"] = "ok" if passes else "verification_failed"
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("layout", choices=["natural", "shuffled"])
    parser.add_argument("output", type=Path)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(measure(args.fixture), allow_nan=False))
        return

    bench = Path(__file__).resolve().parents[1]
    limit = runpy.run_path(str(bench / "compare-cycle-engines.py"))["limited"]
    guard, out = limit(
        [sys.executable, __file__, args.fixture, args.layout, args.output, "--worker"],
        240,
    )
    with args.fixture.open() as f:
        n = int(next(f).split()[1])
    row = dict(
        qubits=n,
        layout=args.layout,
        fixture_sha256=hashlib.sha256(args.fixture.read_bytes()).hexdigest(),
        **guard,
    )
    if guard["status"] == "ok":
        row.update(json.loads(out))
    fields = (
        "qubits layout fixture_sha256 status process_s peak_rss_bytes detail "
        "ordinary_compute_s ordinary_peak_rss_bytes ordinary_max_scaled_error "
        "ordinary_max_occupied_relative representable shots_checked forbidden_shots "
        "max_bias_z scaled_lookup_s occupied forbidden forbidden_exact_zeros "
        "max_occupied_complex_relative max_phase_error_radians "
        "max_log2_probability_error max_forbidden_log2_relative scaled_ok"
    ).split()
    header = not args.output.exists() or not args.output.stat().st_size
    if not header:
        with args.output.open() as f:
            if csv.DictReader(f).fieldnames != fields:
                parser.error("output schema differs; choose a fresh CSV")
    with args.output.open("a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        if header:
            w.writeheader()
        w.writerow(row)
    print(row, flush=True)
    if row["status"] != "ok":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
