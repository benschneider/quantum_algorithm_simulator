"""Time automatic prefix simulation with readout inside bounded callbacks."""

import csv
import hashlib
import random
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def verify(output, routes):
    frames = []
    with output.open("rb") as src:
        for full in (False, True):
            for route in routes.split("|"):
                n = int(route.split()[0])
                (size,) = struct.unpack("<Q", src.read(8))
                data = src.read(size)
                assert len(data) == size and data.startswith(route.encode() + b"\n")
                assert size > 16 * (2**n if full else 32)
                frames.append(hashlib.sha256(data).digest())
        assert not src.read(1)
    assert len(frames) == 16
    return list(zip(frames[:8], frames[8:]))


def compare(worker):
    rng = random.Random(197)
    refs = {}
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["round", "case", "policy", "ms", "peak_MiB", "cpu_ms", "routes", "digest"]
    )
    cases = ["mixed16", "mixed18", "matrix18", "real18", "uneven", "reverse"]
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "outputs"
        for i in range(4):
            rng.shuffle(cases)
            for case in cases:
                policies = ["serial", "direct", "1", "2", "4", "8", "wave4"]
                rng.shuffle(policies)
                for policy in policies:
                    args = [worker, case, policy, "0" if not i else "3"]
                    if not i:
                        args.append(output)
                    row = subprocess.check_output(args, text=True).strip().split(",")
                    digest = ""
                    if not i:
                        frames = verify(output, row[-1])
                        digest = hashlib.sha256(
                            b"".join(a + b for a, b in frames)
                        ).hexdigest()
                        if case == "reverse":
                            frames.reverse()
                        key = "uneven" if case == "reverse" else case
                        assert refs.setdefault(key, frames) == frames, (case, policy)
                    writer.writerow([i, case, policy, *row, digest])
                    sys.stdout.flush()


if __name__ == "__main__":
    if sys.argv[1] == "build":
        sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
        from run import build

        target = Path(sys.argv[2]).resolve()
        target.mkdir(parents=True, exist_ok=True)
        build(target, HERE / "bounded_batch.rs", ("libc", "rayon"))
    else:
        compare(Path(sys.argv[1]).resolve())
