"""Rejoin batches by the live coordinate values at an intermediate cut."""

import csv
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import batches
import reachable
from reachable import dense, mixed, np, POINTS


def cases():
    yield from batches.cases()
    rng = random.Random(10711)
    for seed in range(10301, 10333):
        prog = mixed(rng.randrange(6, 13), rng.randrange(32, 46), seed)
        yield f"fresh-{seed}", prog, np.array([dense(prog, p) for p in POINTS])
    for seed in [11003, 12007]:
        for count in (2, 5, 12):
            for hubs in (1, 2, 3):
                yield reachable.woven(
                    count,
                    hubs,
                    seed,
                    width=7,
                    counts=[34] + [17] * (count - 1),
                    heavy_last=True,
                )


def profile(exe, d):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "case accepted splits chunks max_join_bits peak_payload_bytes work insertions merges reason".split()
    )
    (d / "p").write_text("\n".join(" ".join(map(str, p)) for p in POINTS))
    for name, program, expected in cases():
        (d / "g").write_text(program)
        p = subprocess.run(
            [exe, d / "g", d / "p"], capture_output=True, text=True, check=True
        )
        vals = p.stdout.splitlines()[2:]
        if vals:
            got = np.array([list(map(float, line.split()[1:])) for line in vals])
            assert np.max(abs(got - expected)) < 1e-10
        if p.stderr:
            tag, *counts = p.stderr.splitlines()[0].split()
            assert tag == "join" and len(counts) == 7
            assert int(counts[3]) <= 32768 * 72
            reason = (
                "ok" if vals else ("work" if int(counts[4]) > 524288 else "capacity")
            )
            if vals:
                assert int(counts[4]) <= 524288
            out.writerow([name, int(bool(vals)), *counts, reason])


def deltas(base, final, d):
    (d / "p").write_text("\n".join(" ".join(map(str, p)) for p in POINTS))
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("case equal value_delta gradient_delta".split())
    for name, prog, _ in cases():
        (d / "g").write_text(prog)

        def run(w):
            rows = reachable.tape.bench.measure([w, d / "g", d / "p"])[2]
            return np.array(rows[1:])[:, 1:] if len(rows) > 1 else None

        a = run(base)
        if a is None:
            continue
        b = run(final)
        assert b is not None and a.shape == b.shape
        err = abs(a - b)
        assert np.max(err) < 1e-11
        out.writerow(
            [
                name,
                int((a.view("uint64") == b.view("uint64")).all()),
                err[:, 0].max(),
                err[:, 1:].max(),
            ]
        )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        if sys.argv[1] == "profile":
            profile(sys.argv[2], Path(tmp))
        elif sys.argv[1] == "deltas":
            deltas(*sys.argv[2:], Path(tmp))
        else:
            reachable.run(sys.argv[1:], Path(tmp), False, fixtures=cases)
