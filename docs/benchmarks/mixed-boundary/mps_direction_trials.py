"""Compare automatic MPS batch direction with forced prefix and suffix traversal."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import random
import tempfile
from struct import iter_unpack

from mps_prefix_trials import gates, queries
from run import measured


def digest(data):
    return hashlib.sha256(data).hexdigest()


def errors(reference, candidate):
    expected = [complex(x, y) for x, y in iter_unpack("<dd", reference)]
    actual = [complex(x, y) for x, y in iter_unpack("<dd", candidate)]
    assert len(expected) == len(actual) and expected
    scale = max(map(abs, expected))
    max_abs = max_rel = 0.
    changed = 0
    for i, (x, y) in enumerate(zip(expected, actual)):
        error = abs(x - y)
        assert math.isfinite(error) and error <= 1e-12 * abs(x) + 1e-15 * scale, (i, x, y, error)
        max_abs = max(max_abs, error)
        if x:
            max_rel = max(max_rel, error / abs(x))
        changed += reference[i*16:i*16+16] != candidate[i*16:i*16+16]
    return changed, max_abs, max_rel


def run(binaries, dest, *, ascending=False):
    dest.mkdir(parents=True, exist_ok=True)
    cases = [(64, 4, 256), (256, 4, 256), (65, 1, 256), (64, 4, 2048)]
    configs = [(name, mode) for name in binaries for mode in ("public", "prepared")]
    with tempfile.TemporaryDirectory() as tmp, (dest / "trials.csv").open("w", newline="") as tf, (dest / "checks.csv").open("w", newline="") as cf:
        trials, checks = csv.writer(tf, lineterminator="\n"), csv.writer(cf, lineterminator="\n")
        trials.writerow("qubits rounds queries layout trial method mode prep_ms lookup_ms total_ms peak_mib".split())
        checks.writerow("qubits rounds queries layout method changed_amplitudes max_abs max_relative amplitude_sha256 prefix_windows suffix_windows ambiguous_windows shot_seed shots ordered_shots_sha256".split())
        root = Path(tmp)
        circuit, indices, out, shots = (root / key for key in ("gates", "indices", "values", "shots"))
        for n, rounds, count in cases:
            circuit.write_text("\n".join(gates(n, rounds)))
            layouts = ["site-prefix", "contiguous", "scattered"]
            if (n, count) == (64, 256):
                layouts.append("eight-clusters")
            if ascending:
                layouts = ["ascending"]
            for layout in layouts:
                addresses = (sorted(queries(n, count, "contiguous")) if ascending
                             else queries(n, count, layout))
                indices.write_text("\n".join(map(str, addresses)))
                args = [n, circuit, indices, out]
                outputs = {}
                samples = None
                for name, mode in configs:
                    out.unlink(missing_ok=True)
                    shots.unlink(missing_ok=True)
                    measured([binaries[name], *args, mode, shots], 1)
                    data = out.read_bytes()
                    assert len(data) == 16 * count and outputs.setdefault(name, data) == data
                    stream = shots.read_bytes().splitlines(keepends=True)
                    assert len(stream) == 3 * 256
                    if samples is None:
                        samples = stream
                    assert samples == stream
                windows = [0, 0, 0]
                for i in range(0, count * 16, 256 * 16):
                    part = slice(i, i + 256 * 16)
                    left = outputs["auto"][part] == outputs["prefix"][part]
                    right = outputs["auto"][part] == outputs["suffix"][part]
                    assert left or right
                    windows[2 if left and right else int(right)] += 1
                hashes = {name: digest(data) for name, data in outputs.items()}
                for name, data in outputs.items():
                    difference = errors(outputs["prefix"], data)
                    for i, seed in enumerate((42, 159, 1027)):
                        checks.writerow([n, rounds, count, layout, name, *difference, hashes[name],
                                         *windows, seed, 256, digest(b"".join(samples[i*256:(i+1)*256]))])
                cf.flush()
                order = configs.copy()
                rng = random.Random(197 + n)
                for pair in range(3):
                    rng.shuffle(order)
                    for offset, schedule in enumerate((order, reversed(order))):
                        for name, mode in schedule:
                            out.unlink()
                            stages, _, rss = measured([binaries[name], *args, mode], 1)
                            assert digest(out.read_bytes()) == hashes[name]
                            trials.writerow([n, rounds, count, layout, 1+2*pair+offset, name, mode,
                                             *stages, f"{rss:.4f}"])
                    tf.flush()
                print(n, rounds, count, layout, windows, flush=True)


def dense_reference(binaries, dest):
    import numpy as np
    from run import qulacs_worker

    with tempfile.TemporaryDirectory() as tmp, (dest / "reference.csv").open("w", newline="") as f:
        rows = csv.writer(f, lineterminator="\n")
        rows.writerow(["qubits", "layout", "queries", "method", "max_abs_vs_qulacs"])
        root = Path(tmp)
        circuit, indices, out, ref = (root / key for key in ("gates", "indices", "values", "ref"))
        for n, layout in [(16, "all"), (20, "site-prefix"), (20, "contiguous"), (20, "scattered")]:
            circuit.write_text("\n".join(gates(n, 4)))
            addresses = range(1 << n) if layout == "all" else queries(n, 256, layout)
            indices.write_text("\n".join(map(str, addresses)))
            qulacs_worker(n, circuit, indices, ref)
            expected = np.fromfile(ref, dtype="<c16")
            for name, exe in binaries.items():
                measured([exe, n, circuit, indices, out, "public"], 1)
                actual = np.fromfile(out, dtype="<c16")
                assert actual.shape == expected.shape == (len(addresses),)
                delta = float(np.max(np.abs(actual - expected)))
                assert delta < 1e-7, (n, layout, name, delta)
                rows.writerow([n, layout, len(addresses), name, delta])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("prefix", "suffix", "auto", "dest"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    binaries = {name: getattr(args, name).resolve() for name in ("prefix", "suffix", "auto")}
    run(binaries, args.dest)
    run(binaries, args.dest / "ascending", ascending=True)
    dense_reference(binaries, args.dest)
