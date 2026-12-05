"""Exercise phase arithmetic against complex tapes and independent references."""

import csv
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import boundary
from check_reference import dense
from echo import np
import tape


def mixed(n, count, seed):
    rng = random.Random(seed)
    lines = [str(n), "Z0"]
    for _ in range(count):
        a, b = rng.sample(range(n), 2)
        lines.append(rng.choice([f"H {a}", f"S {a}", f"D {a}", f"C {a} {b}"]))
        axes = " ".join(
            rng.choice("XYZ") + str(i) for i in rng.sample(range(n), rng.randint(1, n))
        )
        lines.append(f"R {rng.randrange(4)} {rng.choice([-0.75, 1.25])} {axes}")
    return "\n".join(lines)


def product(n):
    lines = [str(n), " ".join("Z" + str(i) for i in range(n))]
    for i in range(n):
        for slot, axis, scale in [
            (0, "X", 1),
            (1, "Z", 1),
            (1, "Z", -0.5),
            (1, "Z", 0.25),
            (2, "Y", 1),
        ]:
            lines.append(f"R {slot} {scale} {axis}{i}")
    return "\n".join(lines)


def analytic(n, p):
    a, b, c = p
    b *= 0.75
    sa, sb, sc = np.sin([a, b, c])
    ca, cb, cc = np.cos([a, b, c])
    z = ca * cc - sa * sb * sc
    g = (
        n
        * z ** (n - 1)
        * np.array(
            [-sa * cc - ca * sb * sc, -0.75 * sa * cb * sc, -ca * sc - sa * sb * cc]
        )
    )
    return np.r_[z**n, g]


def cases():
    for n in (1, 64):
        points = np.array(
            [
                [0.0, 0.0, 0.0],
                [0.17, 0.0, 0.12],
                [0.04, 0.23, -0.11],
                [0.14, -0.17, 3.21],
            ]
        )
        yield (
            f"product-{n}",
            product(n),
            list(points),
            np.array([analytic(n, p) for p in points]),
        )
    for n, count in [(4, 16), (8, 20), (12, 24)]:
        for seed in [311, 809, 4021, 5039]:
            prog = mixed(n, count, seed)
            points = list(boundary.POINTS) + [np.array([1.77, -2.41, 0.34, 1.54])]
            yield (
                f"mixed-{n}-{seed}",
                prog,
                points,
                np.array([dense(prog, p) for p in points]),
            )
    yield from tape.cases()


def profile(exe, d):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["case", "nodes", "imaginary"])
    for name, prog, points, expected in cases():
        (d / "g").write_text(prog)
        (d / "p").write_text("\n".join(" ".join(map(str, p)) for p in points))
        proc = subprocess.run(
            [exe, d / "g", d / "p"], capture_output=True, text=True, check=True
        )
        if proc.stderr.endswith("budget\n"):
            assert name == "cross-64-809-4-given"
            continue
        vals = np.array(
            [list(map(float, line.split())) for line in proc.stdout.splitlines()[2:]]
        )
        assert np.max(abs(vals[:, 1:] - expected)) < 1e-10
        nodes, odd = map(int, proc.stderr.split()) if proc.stderr else (0, 0)
        out.writerow([name, nodes, odd])


def stress(workers, d):
    assert len(workers) == 2
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "seed wires pulses active free mode original_nodes tagged_nodes value_error gradient_error gradient_delta zero_sign_changes".split()
    )
    rng = random.Random(5021)
    for seed in range(6101, 6229):
        n, count = rng.randrange(2, 11), rng.randrange(14, 33)
        prog = mixed(n, count, seed)
        points = [
            np.zeros(4),
            np.array([rng.uniform(-4, 4) for _ in range(4)]),
            np.array([rng.uniform(-0.01, 0.01) for _ in range(4)]),
        ]
        (d / "g").write_text(prog)
        (d / "p").write_text("\n".join(" ".join(map(str, p)) for p in points))
        runs = [tape.bench.measure([w, d / "g", d / "p"])[2] for w in workers]
        old, new = [list(map(int, v[0])) for v in runs]
        assert old[:6] == new[:6] and old[7] == new[7]
        err = grad = delta = zeros = ""
        mode = "declined" if old[7] == -1 else "tape" if old[7] == -2 else "enumerated"
        if mode != "declined":
            expected = np.array([dense(prog, p) for p in points])
            a, b = [np.array(v[1:])[:, 1:] for v in runs]
            assert a.shape == b.shape == expected.shape
            assert (a[:, 0] == b[:, 0]).all()
            diff = abs(b - expected)
            err, grad = diff[:, 0].max(), diff[:, 1:].max()
            assert max(err, grad) < 1e-11
            delta = abs(a[:, 1:] - b[:, 1:]).max()
            zeros = np.count_nonzero(np.signbit(a[:, 0]) != np.signbit(b[:, 0]))
        out.writerow(
            [
                seed,
                n,
                count,
                old[2],
                old[4],
                mode,
                old[6],
                new[6],
                err,
                grad,
                delta,
                zeros,
            ]
        )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as t:
        if sys.argv[1] == "profile":
            profile(sys.argv[2], Path(t))
        elif sys.argv[1] == "stress":
            stress(sys.argv[2:], Path(t))
        else:
            tape.run(
                [Path(x) for x in sys.argv[1:]], Path(t), cases, allow_signed_zero=True
            )
