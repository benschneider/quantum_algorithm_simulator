"""Compare bounded traversals of overflowing Pauli response layers."""

import csv
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import reachable
from reachable import dense, mixed, np, POINTS

HERE = Path(__file__).parent


def separate(copies, spectators):
    # Copies of 7206 followed in propagation order by separable pairs of
    # rotations. Interleave the physical blocks without changing each block.
    block = mixed(7, 31, 7206)
    program = reachable.controlled(block, copies, True).splitlines()
    n = 7 * copies
    lines = [
        str(n + spectators),
        program[1] + "".join(f" Z{i}" for i in range(n, n + spectators)),
    ]
    for i in range(n, n + spectators):
        lines.extend([f"R 0 0.75 X{i}", f"R 0 -0.5 X{i}"])
    lines.extend(line.removesuffix(f" Z{n}") for line in program[3:])

    def oracle(p):
        z, *g = dense(block, p)
        c, s = np.cos(p[0] / 4), np.sin(p[0] / 4)
        v = z**copies * c**spectators
        grad = copies * z ** (copies - 1) * c**spectators * np.array(g)
        if spectators:
            grad[0] -= z**copies * spectators * c ** (spectators - 1) * s / 4
        return np.r_[v, grad]

    return (
        f"blocks-{copies}-{spectators}",
        "\n".join(lines),
        np.array([oracle(p) for p in POINTS]),
    )


def cases():
    with (HERE / "reachable/trials.csv").open() as f:
        for r in csv.DictReader(f):
            if (
                r["method"] == "grouped"
                and r["trial"] == "0"
                and r["mode"] == "declined"
            ):
                seed = int(r["case"][6:])
                prog = mixed(int(r["n"]), int(r["rotations"]), seed)
                yield f"limit-{seed}", prog, np.array([dense(prog, p) for p in POINTS])
    rng = random.Random(9349)
    for seed in range(9101, 9149):
        prog = mixed(rng.randrange(6, 13), rng.randrange(30, 46), seed)
        yield f"new-{seed}", prog, np.array([dense(prog, p) for p in POINTS])
    for n, extra in [(1, 128), (2, 0), (3, 128), (4, 128)]:
        yield separate(n, extra)
    block = mixed(7, 31, 7206)
    for n in [1, 2, 3]:
        prog = reachable.controlled(block, n, True)
        yield (
            f"connected-{n}",
            prog,
            np.array([reachable.oracle(block, n, p) for p in POINTS]),
        )


def profile(exe, d):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "case accepted splits chunks peak_capacity charged_work overflow_checks".split()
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
            assert tag == "batch"
            assert int(counts[2]) <= 32768
            if vals:
                assert int(counts[3]) <= 524288
            out.writerow([name, int(bool(vals)), *counts])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        if sys.argv[1] == "profile":
            profile(sys.argv[2], Path(tmp))
        else:
            reachable.run(sys.argv[1:], Path(tmp), False, fixtures=cases)
