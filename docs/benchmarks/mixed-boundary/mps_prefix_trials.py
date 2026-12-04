"""Compare frozen scalar and current general-MPS batch readouts in fresh processes."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import random
import tempfile
from struct import iter_unpack

from run import measured


def gates(n, rounds):
    ops = []
    for layer in range(rounds):
        for q in range(n):
            angle = ((7 * q + 19 * layer) % 23 + 1) / 9
            ops.extend([f"Ry {q} {angle}", f"Rz {q} {0.75 * angle}"])
        for offset in (0, 1):
            ops.extend(f"CX {q} {q+1}" for q in range(offset, n-1, 2))
    # Keep the final entangling layer in the evolved prefix.
    ops.append("Rz 0 0.25")
    return ops


def queries(n, count, layout):
    rng = random.Random(737 + n)
    bits = (count - 1).bit_length()
    common = rng.getrandbits(n - bits)
    if layout == "site-prefix":
        result = [(i << (n - bits)) | common for i in range(count)]
    elif layout == "eight-clusters":
        suffix_bits = bits - 3
        prefixes = []
        while len(prefixes) < 8:
            candidate = rng.getrandbits(n - suffix_bits)
            if candidate not in prefixes:
                prefixes.append(candidate)
        result = [(i << (n - suffix_bits)) | prefix for prefix in prefixes for i in range(count // 8)]
    elif layout == "contiguous":
        result = [(common << bits) | i for i in range(count)]
    else:
        result = []
        seen = set()
        while len(result) < count:
            value = rng.getrandbits(n)
            if value not in seen:
                seen.add(value)
                result.append(value)
    rng.shuffle(result)
    return result


def run(before, after, dest, *, quick=False):
    dest.mkdir(exist_ok=True, parents=True)
    cases = [(64, 4, 256), (256, 4, 256), (65, 1, 256), (64, 4, 2048)]
    configs = [(build, mode) for build in ("scalar", "sharing") for mode in ("public", "prepared")]
    with tempfile.TemporaryDirectory() as temp, (dest / "trials.csv").open("w", newline="") as t, (dest / "checks.csv").open("w", newline="") as c:
        trials, checks = csv.writer(t, lineterminator="\n"), csv.writer(c, lineterminator="\n")
        trials.writerow("qubits rounds queries layout trial build mode prep_ms lookup_ms total_ms peak_mib".split())
        checks.writerow("qubits rounds queries layout scalar_rows shared_rows nonzero amplitudes_sha256 shot_seed shots ordered_shots_sha256".split())
        root = Path(temp)
        gates_file, indices, values, shots = (root / k for k in ("gates", "indices", "values", "shots"))
        for n, rounds, count in cases[:1] if quick else cases:
            gates_file.write_text("\n".join(gates(n, rounds)))
            layouts = ["site-prefix", "contiguous", "scattered"]
            if (n, count) == (64, 256):
                layouts.append("eight-clusters")
            for layout in layouts:
                addresses = queries(n, count, layout)
                indices.write_text("\n".join(map(str, addresses)))
                sites = (n + 1) // 2
                # Linear MPS visits neighboring physical pairs, swapping the two legs on odd sites.
                # Swapping within a pair preserves equality of its projected prefix.
                shared_rows = sum(len({a & ((1 << (2*k)) - 1) for a in addresses[i:i+256]})
                                  for i in range(0, count, 256) for k in range(1, sites+1))
                args = [n, gates_file, indices, values]
                fingerprints = set()
                samples = None
                # Dedicated checks keep the second evolution and sampling outside peak RSS measurements.
                for build, mode in configs:
                    exe = before if build == "scalar" else after
                    values.unlink(missing_ok=True)
                    measured([exe, *args, mode, shots], 1)
                    data = values.read_bytes()
                    assert len(data) == count * 16
                    pairs = list(iter_unpack("<dd", data))
                    assert all(math.isfinite(x) and math.isfinite(y) for x, y in pairs)
                    nonzero = sum(x != 0 or y != 0 for x, y in pairs)
                    assert nonzero > 0
                    fingerprints.add(hashlib.sha256(data).hexdigest())
                    stream = shots.read_bytes().splitlines(keepends=True)
                    assert len(stream) == 3 * 256
                    if samples is None:
                        samples = stream
                    assert samples == stream
                assert len(fingerprints) == 1, (n, rounds, count, layout)
                digest = fingerprints.pop()
                for i, seed in enumerate((42, 159, 1027)):
                    checks.writerow([n, rounds, count, layout, sites*count, shared_rows, nonzero, digest, seed, 256,
                                     hashlib.sha256(b"".join(samples[i*256:(i+1)*256])).hexdigest()])
                c.flush()
                order = configs.copy()
                rng = random.Random(197 + n)
                for pair in range(1 if quick else 3):
                    rng.shuffle(order)
                    for offset, schedule in enumerate((order, reversed(order))):
                        for build, mode in schedule:
                            exe = before if build == "scalar" else after
                            values.unlink()
                            stages, _, rss = measured([exe, *args, mode], 1)
                            assert hashlib.sha256(values.read_bytes()).hexdigest() == digest
                            trials.writerow([n, rounds, count, layout, 1+2*pair+offset, build, mode,
                                             *stages, f"{rss:.4f}"])
                    t.flush()
                print(n, rounds, count, layout, "verified", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("before", "after", "dest"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    run(args.before.resolve(), args.after.resolve(), args.dest, quick=args.quick)
