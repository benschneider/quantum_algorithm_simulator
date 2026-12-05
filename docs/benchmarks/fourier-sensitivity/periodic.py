"""Compare public Fourier-sandwich lookup on translated diagonal wire bands."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
from run import measured  # noqa: E402

# Width, highest diagonal wire, input support, output count, middle.
CASES = [
    (12, 2, 4096, 32, "complete"),
    (16, 2, 65536, 256, "complete"),
    (16, 2, 65536, 65536, "complete"),
    (16, 7, 64, 256, "complete"),
    (16, 7, 65536, 65536, "complete"),
    (20, 2, 1048576, 256, "complete"),
    (20, 12, 64, 256, "complete"),
    (20, 12, 1048576, 256, "complete"),
    (20, 19, 64, 256, "complete"),
    (16, 7, 64, 256, "remap"),
    (16, 7, 64, 256, "middle-mix"),
]


def reference(w, top, support, count, kind):
    n = 1 << w
    x = np.zeros(n, dtype=np.complex128)
    ids = np.arange(support)
    norm = float(np.float32(1) / np.sqrt(np.float32(support)))
    x[(193 * ids + 7) % n] = norm * np.array([1, 1j, -1, -1j])[(ids ^ (ids >> 2)) % 4]
    y = np.fft.ifft(x, norm="ortho")
    bits = np.arange(n)
    y[(bits >> top) & 1 == 1] *= -1
    y[(bits >> (top - 2)) & 1 == 1] *= np.exp(1j * np.pi / 4)
    if kind == "middle-mix":
        a, b = y[::2].copy(), y[1::2].copy()
        y[::2], y[1::2] = (a + b) / np.sqrt(2), (a - b) / np.sqrt(2)
    y = np.fft.ifft(y, norm="ortho")
    queries = (16381 * np.arange(count) + 17) % n
    if count < n:
        queries[:4] = [n - 7, n - 6, n - 8, n - 7]
    if kind == "remap":
        queries ^= (queries >> 1) & 1
        swapped = ((queries >> (w - 1)) ^ queries) & 1
        queries ^= (swapped << (w - 1)) | swapped
        queries ^= 1
    return y[queries]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("before", "after", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--repeats", default=5, type=int)
    args = parser.parse_args()
    workers = [("before", args.before), ("after", args.after)]
    with tempfile.TemporaryDirectory() as tmp, args.output.open("w", newline="") as f:
        out = Path(tmp) / "output"
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "wires top support outputs kind trial build route ms peak_mib max_abs digest".split()
        )
        for case in CASES:
            w, top, support, count, kind = case
            expected = reference(*case)
            digests = {}
            for trial in range(args.repeats):
                for name, exe in workers[:: (-1 if trial % 2 else 1)]:
                    fields, _, rss = measured(
                        [exe, w, 8, support, count, kind, "public", out, top], 1
                    )
                    route, ms = fields
                    data = out.read_bytes()
                    actual = np.frombuffer(data, dtype="<c16")
                    assert actual.shape == expected.shape
                    error = float(np.max(np.abs(actual - expected)))
                    assert error < 2e-6, (case, error)
                    digest = sha256(data).hexdigest()
                    assert digests.setdefault(name, digest) == digest
                    writer.writerow(
                        [*case, trial + 1, name, route, ms, f"{rss:.4f}", error, digest]
                    )
                if kind == "middle-mix":
                    assert digests["before"] == digests["after"]
                f.flush()


if __name__ == "__main__":
    main()
