"""Compare exact public batch outputs, query time and peak RSS."""
import csv
import hashlib
from pathlib import Path
from statistics import median
import sys

from compare_release import run


def compare(before, after, suite=None):
    builds = [("before", Path(before).resolve()), ("after", Path(after).resolve())]
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("width", "case", "addresses", "trial", "workers", "build", "first_s",
                  "warm_s", "peak_MiB", "batch", "digest"))
    cases = [(n, "tilted", 64) for n in (12, 15, 16, 18, 20, 22)]
    cases += [(16, kind, 64) for kind in ("128", "mix", "cancel")]
    cases += [(20, "tilted", q) for q in (1, 512, 4096, 4097)]
    if suite == "--alternate":
        cases = [(n, tail, 64) for n in (16, 20, 22) for tail in
                 ("reroute", "third", "ring", "triple", "tilted")]
        cases += [(16, kind, 64) for kind in ("128", "mix", "cancel", "detach")]
        cases += [(20, "ring", q) for q in (1, 4097)]
    elif suite == "--local":
        cases = [(n, tail, 64) for n in (16, 20, 22) for tail in
                 ("interleaved", "spectator", "zero", "one", "latejoin", "tilted")]
        cases += [(16, kind, 64) for kind in ("hub", "detach", "ring", "128")]
        cases += [(20, "interleaved", q) for q in (1, 4097)]
    elif suite == "--real-tail":
        cases = [(n, "real-tail", 64) for n in (16,20,22)]
    elif suite == "--real":
        cases = [(n, tail, 64) for n in (16, 20, 22) for tail in
                 ("unequal", "real-forward", "real-chain", "real-tree", "real-shuffle", "real-triple","real-tail","tilted")]
        cases += [(16, kind, 64) for kind in ("undo", "real-mixed", "ring", "mix", "cancel", "detach")]
        cases += [(20, "unequal", q) for q in (1, 4097)]
    elif suite is not None:
        raise ValueError(suite)
    wide = before == "--wide"
    if wide:
        # Run only after the guarded wide scalar-reference test passes in this build.
        builds = builds[1:]
        kind = {"--alternate": "ring", "--local": "interleaved", "--real": "real-triple"}.get(suite, "tilted")
        cases = [(n, kind, 64) for n in (32, 64, 100, 128)]
    for width, tail, q in cases:
        reference = None
        for trial in range(4):
            order = 1 if trial % 2 == 0 else -1
            for count in (1, 4, 8)[::order]:
                for label, path in builds[::order]:
                    samples, peak = run([path, str(width), tail, "--query-only", str(q)], count)
                    assert len(samples) == 5
                    for _, batch, raw in samples:
                        bits = bytes.fromhex(raw)
                        assert len(bits) == q * 16
                        if reference is None:
                            reference = bits
                        assert reference == bits, (width, tail, q, trial, count, label, batch)
                    out.writerow((width, tail, q, trial, count, label, samples[0][0],
                                  median(float(row[0]) for row in samples[1:]), peak,
                                  batch, hashlib.sha256(bits).hexdigest()))


if __name__ == "__main__":
    csv.field_size_limit(1 << 20)
    compare(*sys.argv[1:])
