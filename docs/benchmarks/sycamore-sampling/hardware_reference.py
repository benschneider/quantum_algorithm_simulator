"""Check the Sunway hardware probability archive against the seed-0 circuit and shots.

Usage: python hardware_reference.py CIRCUIT.py CIRCUIT.qsim amps3M.zip SHOTS.txt
Inputs are checked by digest. No circuit or sample generation is performed.
"""

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

import cirq
import numpy as np

from depth_reference import DIGEST, load_circuit

COMMIT = "1d3c4153fc2317444f6be6cb070469bf3b754050"
QSIM_HASH = "510ddf83da89e3bf62eb7b0353c70a8787f252c05ab02ca554a69d1c363c63db"
ARCHIVE_HASH = "a86a21773498402ab8594476a0b220e3d29ad1a9e1a68d10fc269cd41eaa5e2c"
SHOTS_HASH = "646d82d5b5e7b558f6b35434da257e2e9cb9ed0f4088f47d7ec1991a5847763a"
WIDTH = 53


def require_digest(path, expected):
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
            raise ValueError(f"Unexpected digest for {path.name}")


def circuit_agreement(cirq_path, qsim_path):
    wires, moments = load_circuit(cirq_path)
    require_digest(qsim_path, QSIM_HASH)
    indices = {wire: i for i, wire in enumerate(wires)}
    # In a moment the gates are disjoint; only their time and wires matter.
    remaining = {(t, tuple(indices[q] for q in op.qubits)): cirq.unitary(op)
                 for t, moment in enumerate(moments) for op in moment}
    roots = {"x_1_2": cirq.X**0.5, "y_1_2": cirq.Y**0.5,
             "hz_1_2": cirq.PhasedXPowGate(exponent=0.5, phase_exponent=0.25)}
    counts = Counter()
    maximum = 0.0
    with qsim_path.open() as source:
        if int(next(source)) != WIDTH:
            raise ValueError("Unexpected qsim width")
        for line in source:
            step, name, *args = line.split()
            if name == "fs":
                a, b, theta, phi = args
                indices_used = (int(a), int(b))
                gate = cirq.FSimGate(theta=float(theta), phi=float(phi))
            elif name == "rz":
                a, angle = args
                indices_used = (int(a),)
                gate = cirq.rz(float(angle))
            else:
                a, = args
                indices_used = (int(a),)
                gate = roots[name]
            expected = remaining.pop((int(step), indices_used))
            candidate = cirq.unitary(gate)
            phase = np.vdot(candidate, expected)
            error = np.max(np.abs(candidate * (phase / abs(phase)) - expected))
            maximum = max(maximum, float(error))
            counts[name] += 1
    if remaining or maximum > 1e-12:
        raise ValueError(f"Circuit mismatch: {len(remaining)} missing, error {maximum}")
    return {"moments": len(moments), "gates": counts.total(), "gate_counts": dict(counts),
            "max_gate_matrix_error_up_to_global_phase": maximum}


def valid_label(label):
    return len(label) == WIDTH and label.count(b"0") + label.count(b"1") == WIDTH


def read_shots(path):
    require_digest(path, SHOTS_HASH)
    with path.open("rb") as handle:
        shots = Counter(line.rstrip(b"\n") for line in handle)
    if shots.total() != 1_000_000 or not all(map(valid_label, shots)):
        raise ValueError("Expected a million binary shots of width 53")
    return shots


def archive_report(archive, shots):
    require_digest(archive, ARCHIVE_HASH)
    count = 0
    mean = m2 = 0.0
    max_rel_error = 0.0
    direct_hits, reversed_hits = set(), set()
    with ZipFile(archive) as bundle, bundle.open("amps3M_all.txt") as rows:
        for row in rows:
            label, amplitude, probability = row.split()
            if not valid_label(label):
                raise ValueError("Bad hardware label")
            p = float(probability)
            if not math.isfinite(p) or not 0 < p <= 1:
                raise ValueError("Unexpected ideal probability")
            re, im = map(float, amplitude.strip(b"()").split(b","))
            max_rel_error = max(max_rel_error, abs((re * re + im * im) / p - 1))
            if label in shots:
                direct_hits.add(label)
            if label[::-1] in shots:
                reversed_hits.add(label[::-1])
            x = (1 << WIDTH) * p - 1
            count += 1
            difference = x - mean
            mean += difference / count
            m2 += difference * (x - mean)
    if count != 3_000_000 or max_rel_error > 2e-5:
        raise ValueError("Published probability table failed consistency checks")
    return {"hardware_rows": count, "hardware_linear_xeb": mean,
            "hardware_xeb_iid_standard_error": math.sqrt(m2 / (count * (count - 1))),
            "max_relative_p_error_from_rounded_complex_column": max_rel_error,
            "model_shots": shots.total(), "unique_model_shots": len(shots),
            "model_shots_with_hardware_label_as_written": sum(shots[s] for s in direct_hits),
            "model_shots_with_reversed_hardware_label": sum(shots[s] for s in reversed_hits),
            "unrestricted_model_xeb": None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("cirq", "qsim", "archive", "shots"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    report = {"source": f"https://github.com/leao077/ma_TNC/tree/{COMMIT}",
              "paper": "https://doi.org/10.1103/PhysRevLett.132.030601",
              "sha256": {"cirq": DIGEST, "qsim": QSIM_HASH, "archive": ARCHIVE_HASH,
                         "frozen_moving_cap32_shots": SHOTS_HASH},
              "circuit_agreement": circuit_agreement(args.cirq, args.qsim),
              "probabilities": archive_report(args.archive, read_shots(args.shots)),
              "scope": "XEB and its standard error describe the published hardware shot rows. "
                       "The archive README does not specify which wire is the leftmost character. "
                       "Both whole-string orientations were checked for frozen model shots. "
                       "The archive does not establish their unrestricted XEB."}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
