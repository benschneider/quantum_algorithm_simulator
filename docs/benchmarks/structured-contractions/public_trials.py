"""Matched fresh-process public API timings, RSS and independent Fourier references."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
from run import measured  # noqa: E402

CASES = [
    (12, 8, 4, 16, "complete"),
    (12, 8, 4096, 256, "complete"),
    (16, 8, 64, 256, "complete"),
    (16, 8, 128, 256, "complete"),
    (16, 8, 129, 256, "complete"),
    (16, 8, 2048, 256, "complete"),
    (16, 8, 2049, 256, "complete"),
    (16, 8, 4, 65536, "complete"),
    (16, 8, 16, 65536, "complete"),
    (20, 2, 4, 16, "complete"),
    (20, 8, 64, 256, "complete"),
    (16, 8, 64, 256, "middle-mix"),
    (12, 8, 4, 16, "edited"),
    (12, 8, 4, 16, "partial"),
    (16, 8, 64, 256, "remap"),
]


def build(folder, manifest):
    folder = folder.resolve()
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / "target"
    proc = subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--offline",
            "--locked",
            "--lib",
            "--features",
            "quadratic-stabilizer-index",
            "--manifest-path",
            manifest,
            "--target-dir",
            target,
            "--message-format=json-render-diagnostics",
        ],
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    entries = [json.loads(line) for line in proc.stdout.splitlines()]
    libs = {
        e["target"]["name"]: f
        for e in entries
        if e["reason"] == "compiler-artifact"
        for f in e["filenames"]
        if f.endswith(".rlib")
    }
    cmd = [
        "rustc",
        "--edition=2021",
        "-C",
        "opt-level=3",
        HERE / "public_lookup.rs",
        "-L",
        f"dependency={target}/release/deps",
    ]
    for name in ("quantsim_core", "num_complex"):
        cmd += ["--extern", f"{name}={libs[name]}"]
    subprocess.run([*cmd, "-o", folder / "worker"], check=True)
    return folder / "worker"


def reference(wires, windows, support, count, kind):
    import numpy as np

    n = 2**wires
    state = np.zeros(n, dtype=np.complex128)
    ids = np.arange(support)
    scale = np.float32(1) / np.sqrt(np.float32(support))
    state[(193 * ids + 7) % n] = np.array([1, 1j, -1, -1j])[
        (ids ^ (ids >> 2)) % 4
    ] * float(scale)
    freq = np.fft.ifft(state, norm="ortho")
    bits = np.arange(n)
    freq[bits >> (wires - 1) != 0] *= -1
    if windows == 8:
        freq[(bits >> (wires - 3)) & 1 != 0] *= np.exp(1j * np.pi / 4)
    if kind == "middle-mix":
        even = freq[::2].copy()
        odd = freq[1::2].copy()
        freq[::2] = (even + odd) / np.sqrt(2)
        freq[1::2] = (even - odd) / np.sqrt(2)
    if kind in ("edited", "partial"):
        # Qulacs evolves individual gates in the second, edited or partial transform.
        from qulacs import QuantumState, QuantumCircuit
        from qulacs.gate import DiagonalMatrix

        q = QuantumCircuit(wires)
        for column in range(wires if kind == "partial" else 2 * wires):
            for target in reversed(range(wires)):
                hcol = 2 * (wires - 1 - target)
                if column == hcol:
                    if kind == "edited" and target == 0:
                        q.add_X_gate(target)
                    else:
                        q.add_H_gate(target)
                ctrl = target - (column - hcol)
                if 0 <= ctrl < target:
                    phase = np.exp(1j * np.pi / (1 << (target - ctrl)))
                    q.add_gate(DiagonalMatrix([ctrl, target], [1, 1, 1, phase]))
            if column == 2 * wires - 1:
                for i in range(wires // 2):
                    q.add_SWAP_gate(i, wires - 1 - i)
        qs = QuantumState(wires)
        qs.load(freq)
        q.update_quantum_state(qs)
        values = qs.get_vector()
    else:
        values = np.fft.ifft(freq, norm="ortho")
    query = (16381 * np.arange(count) + 17) % n
    if count < n:
        query[:4] = [n - 7, n - 6, n - 8, n - 7]
    if kind == "remap":
        query ^= (query >> 1) & 1
        swap = ((query >> (wires - 1)) ^ query) & 1
        query ^= (swap << (wires - 1)) | swap
        query ^= 1
    return values[query]


def run(before, after, dest, repeats):
    import numpy as np

    # Hash each build once. Rust RSS covers the process including authored input.
    configs = [("before", before, "public")]
    if after:
        configs.append(("after", after, "public"))
    configs.append(("dense", before, "dense"))
    hashes = {
        name: hashlib.sha256(exe.read_bytes()).hexdigest() for name, exe, _ in configs
    }
    with dest.open("w", newline="") as f, tempfile.TemporaryDirectory() as d:
        out = Path(d) / "values"
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "wires intervals support outputs circuit trial build route public_ms peak_mib max_abs max_error_over_peak output_sha256 worker_sha256".split()
        )
        for case in CASES:
            expected = reference(*case)
            fingerprints = {}
            routes = {}
            for trial in range(repeats):
                j = trial % len(configs)
                for name, exe, mode in configs[j:] + configs[:j]:
                    out.unlink(missing_ok=True)
                    fields, _, rss = measured([exe, *case, mode, out], 1)
                    route, ms = fields
                    assert routes.setdefault(name, route) == route
                    data = out.read_bytes()
                    digest = hashlib.sha256(data).hexdigest()
                    assert fingerprints.setdefault(name, digest) == digest
                    actual = np.frombuffer(data, dtype="<c16")
                    assert actual.shape == expected.shape
                    abs_err = float(np.max(np.abs(actual - expected)))
                    rel = abs_err / max(np.max(np.abs(expected)), 1e-300)
                    assert abs_err < 2e-5 and rel < 2e-4, (case, name, abs_err, rel)
                    if case[3] < 2 ** case[0]:
                        assert actual[:1].tobytes() == actual[3:4].tobytes()
                    writer.writerow(
                        [
                            *case,
                            trial + 1,
                            name,
                            route,
                            ms,
                            f"{rss:.4f}",
                            abs_err,
                            rel,
                            digest,
                            hashes[name],
                        ]
                    )
                f.flush()
            if after and case[4] in ("edited", "partial"):
                assert (
                    routes["after"] == routes["before"]
                    and fingerprints["after"] == fingerprints["before"]
                )
            if after and case[4] in ("complete", "remap"):
                wires, _, support, outputs, _ = case
                n = 1 << wires
                direct = support * outputs <= n * wires // 2 and support <= n // 3
                assert routes["after"] == (
                    "FourierWindow" if direct else "FourierFft"
                ), (case, routes)
            elif after and case[4] == "middle-mix":
                assert routes["after"] == "Dense", routes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path)
    parser.add_argument(
        "--manifest", type=Path, default=ROOT / "crates/quantsim_core/Cargo.toml"
    )
    parser.add_argument("--before", type=Path)
    parser.add_argument("--after", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--repeats", type=int, default=5)
    a = parser.parse_args()
    if a.build:
        build(a.build, a.manifest)
    else:
        if not a.before or not a.output or a.repeats < 1:
            parser.error(
                "a baseline worker, output path and positive repeat count are required"
            )
        run(
            a.before.resolve(),
            a.after.resolve() if a.after else None,
            a.output,
            a.repeats,
        )
