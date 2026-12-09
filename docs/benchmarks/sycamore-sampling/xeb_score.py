"""Score held-out shots against independently supplied ideal probabilities."""

import argparse
import hashlib
import json
import math
from itertools import zip_longest
from pathlib import Path


def score(shots, references, qubits, expected_shots):
    """Both input streams use one q0-first bitstring per line, in shot order."""
    if not 1 <= qubits <= 53 or expected_shots < 2:
        raise ValueError("specify 1 to 53 qubits and at least two expected shots")
    dimension = 1 << qubits
    digest = hashlib.sha256()
    mean = m2 = 0.0
    count = 0
    for count, (shot, reference) in enumerate(zip_longest(shots, references), 1):
        if shot is None or reference is None:
            raise ValueError(f"row {count}: shot and reference counts differ")
        if count > expected_shots:
            raise ValueError(f"more than {expected_shots} shots")
        bits = shot.rstrip("\r\n")
        if len(bits) != qubits or any(bit not in "01" for bit in bits):
            raise ValueError(f"row {count}: expected exactly {qubits} binary digits")
        fields = reference.split()
        if len(fields) != 2 or fields[0] != bits:
            raise ValueError(f"row {count}: expected matching bitstring and ideal probability")
        try:
            probability = float(fields[1])
        except ValueError as error:
            raise ValueError(f"row {count}: invalid ideal probability") from error
        if not 0.0 <= probability <= 1.0:
            raise ValueError(f"row {count}: ideal probability outside [0, 1]")

        digest.update((bits + "\n").encode("ascii"))
        value = dimension * probability - 1.0
        delta = value - mean
        mean += delta / count
        m2 += delta * (value - mean)

    if count != expected_shots:
        raise ValueError(f"expected {expected_shots} shots, received {count}")
    se = math.sqrt(m2 / (count - 1) / count)
    radius = 1.959963984540054 * se
    return {"qubits": qubits, "shots": count, "shots_sha256_q0_first_lf": digest.hexdigest(),
            "linear_xeb": mean, "iid_standard_error": se,
            "iid_normal_95_interval": [mean - radius, mean + radius]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shots", type=Path, help="one q0-first bitstring per line")
    parser.add_argument("references", type=Path, help="bitstring and ideal probability per line")
    parser.add_argument("--qubits", required=True, type=int)
    parser.add_argument("--expected-shots", required=True, type=int)
    args = parser.parse_args()
    try:
        with args.shots.open(encoding="ascii") as shots, args.references.open(encoding="ascii") as refs:
            report = score(shots, refs, args.qubits, args.expected_shots)
    except (OSError, ValueError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")
    print(json.dumps(report, indent=2, allow_nan=False))
