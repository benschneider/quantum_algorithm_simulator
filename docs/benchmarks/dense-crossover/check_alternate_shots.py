"""Compare the grouped full exports and 128 seeded shots on phase fixtures."""
import csv
import hashlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from compare_release import run


def verify(before, after, suite=None):
    cases = ("reroute", "third", "ring", "triple", "detach", "tilted")
    if suite == "--local":
        cases = ("interleaved", "spectator", "zero", "one", "latejoin", "hub")
    elif suite == "--real":
        cases = ("unequal", "real-forward", "real-chain", "real-tree", "real-shuffle", "real-mixed","real-triple","real-tail")
    elif suite is not None:
        raise ValueError(suite)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("width", "case", "workers", "build", "amplitude_sha256", "shots_sha256"))
    with TemporaryDirectory() as folder:
        file = Path(folder) / "export"
        for n in (16, 20, 22):
            for case in cases:
                reference = None
                for workers in (1, 4):
                    for side, binary in [("before", before), ("after", after)]:
                        run([binary, str(n), f"phase-{case}", "0", file], workers)
                        with file.open("rb") as stream:
                            amps = stream.read(16 << n)
                            shots = stream.read()
                        assert len(amps) == 16 << n and shots.endswith(b"]\n")
                        if reference is None:
                            reference = amps, shots
                        assert (amps, shots) == reference, (n, case, workers, side)
                        out.writerow((n, case, workers, side, hashlib.sha256(amps).hexdigest(),
                                      hashlib.sha256(shots).hexdigest()))
                        file.unlink()


if __name__ == "__main__":
    verify(*sys.argv[1:])
