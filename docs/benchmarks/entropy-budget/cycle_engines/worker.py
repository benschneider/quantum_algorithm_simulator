"""Run one external engine and check its native amplitudes and sampled counts."""

import argparse
from collections import Counter
import importlib
import json
import math
from pathlib import Path
import sys


def read_fixture(path):
    with path.open() as source:
        tag, width, family, shots, seed = next(source).split()
        assert (tag, family) == ("fixture", "shared")
        n = int(width)
        signs, edges, targets, probes = [None] * n, [], [], []
        for line in source:
            tag, *fields = line.split()
            if tag == "sign":
                q, sign = map(int, fields)
                assert signs[q] is None and sign in (0, 1)
                signs[q] = sign
            elif tag == "edge":
                a, b, turn = map(int, fields)
                assert turn in (1, 3)
                edges.append((a, b, turn))
            elif tag == "target":
                targets.append(int(fields[0]))
            elif tag == "amp":
                index, re, im, occupied = fields
                probes.append(
                    (int(index, 16), complex(float(re), float(im)), bool(int(occupied)))
                )
            else:
                raise ValueError(f"unknown fixture record {tag}")
        assert None not in signs and len(probes) == 64
        return n, signs, edges, targets, probes, int(shots), int(seed)


def check_amplitudes(probes, actual):
    if len(probes) != len(actual) or not all(
        math.isfinite(z.real) and math.isfinite(z.imag) for z in actual
    ):
        return None, None, False
    peak = max(abs(z) for _, z, _ in probes)
    errors = [abs(z - ref) for (_, ref, _), z in zip(probes, actual)]
    scaled = max(errors) / peak if peak else None
    relative = max(
        (
            err / abs(ref)
            for (_, ref, occupied), err in zip(probes, errors)
            if occupied and ref
        ),
        default=None,
    )
    if not peak:
        return None, None, all(z == 0 for z in actual)
    if not math.isfinite(scaled) or not math.isfinite(relative):
        return (
            scaled if math.isfinite(scaled) else None,
            relative if math.isfinite(relative) else None,
            False,
        )
    return scaled, relative, scaled <= 1e-7 and relative <= 1e-7


def check_samples(n, signs, edges, targets, counts):
    neighbors = {q: [] for q in targets}
    for a, b, turn in edges:
        if a in neighbors:
            neighbors[a].append((b, turn))
        if b in neighbors:
            neighbors[b].append((a, turn))
    exterior = [q for q in range(n) if q not in neighbors]
    total, forbidden = 0, 0
    eligible, ones = [0] * n, [0] * n
    for word, count in counts.items():
        assert isinstance(count, int) and count > 0
        total += count
        if word < 0 or word.bit_length() > n:
            forbidden += count
            continue
        for q in exterior:
            eligible[q] += count
            ones[q] += count * ((word >> q) & 1)
        violates_support = False
        for q in targets:
            phase = 2 * signs[q] + sum(
                turn * ((word >> a) & 1) for a, turn in neighbors[q]
            )
            bit = (word >> q) & 1
            if phase % 2:
                eligible[q] += count
                ones[q] += count * bit
            elif bit != (phase % 4) // 2:
                violates_support = True
        if violates_support:
            forbidden += count
    max_z = max(
        (abs(2 * k - m) / math.sqrt(m) for k, m in zip(ones, eligible) if m),
        default=None,
    )
    return total, forbidden, max_z


def read_quantsim(path, addresses):
    saved_addresses, amplitudes, counts = [], [], Counter()
    with path.open() as source:
        for line in source:
            tag, *v = line.split()
            if tag == "amp":
                saved_addresses.append(int(v[0], 16))
                amplitudes.append(complex(float(v[1]), float(v[2])))
            elif tag == "shot":
                counts[int(v[0], 16)] += 1
    assert saved_addresses == addresses, (
        "native probe addresses differ from reference inputs"
    )
    return 0, amplitudes, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "engine", choices=["aer_mps", "mqt_dd", "qulacs_dense", "quantsim"]
    )
    parser.add_argument("fixture", type=Path)
    parser.add_argument("evidence", type=Path, nargs="?")
    args = parser.parse_args()
    if (args.engine == "quantsim") != (args.evidence is not None):
        parser.error("quantsim requires a native evidence file")
    n, signs, edges, targets, probes, shots, seed = read_fixture(args.fixture)
    addresses = [x for x, _, _ in probes]
    if args.engine == "quantsim":
        elapsed, amplitudes, counts = read_quantsim(args.evidence, addresses)
    else:
        run = importlib.import_module(args.engine).run
        elapsed, amplitudes, counts = run(
            n, signs, edges, targets, addresses, shots, seed
        )
    print(
        f"Engine completed in {elapsed:.6f} s; checking readout",
        file=sys.stderr,
        flush=True,
    )
    scaled, relative, amplitudes_ok = check_amplitudes(probes, amplitudes)
    checked, forbidden, max_z = check_samples(n, signs, edges, targets, counts)
    if max_z is not None and max_z > 5:
        print(
            f"Sampled fair-bit marginal exceeds five standard errors (|z|={max_z:.2f})",
            file=sys.stderr,
        )
    print(
        json.dumps(
            {
                "status": "ok"
                if amplitudes_ok and checked == shots and not forbidden
                else "verification_failed",
                "compute_s": elapsed,
                "max_scaled_error": scaled,
                "max_occupied_relative": relative,
                "forbidden_shots": forbidden,
                "shots_checked": checked,
                "max_bias_z": max_z,
                "representable": sum(
                    1 for _, ref, occupied in probes if occupied and ref
                ),
            },
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
