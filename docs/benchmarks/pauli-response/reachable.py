"""Dense reference, reachable assignments and even-phase ablation."""

import csv
from pathlib import Path
import random
import subprocess
import sys
import tempfile

from hermitian import dense, mixed, np, tape


POINTS = [
    np.array(p)
    for p in (
        [0.0, 0.0, 0.0, 0.0],
        [0.03, -0.01, 0.02, 0.05],
        [-0.25, 0.13, 0.31, -0.1],
        [2.31, -1.17, 0.71, 0.0],
    )
]


def controlled(block, copies, interleaved):
    lines = block.splitlines()
    n = int(lines[0])
    hub = n * copies
    sections = []
    for k in range(copies):
        seq = []
        for line in lines[2:]:
            op, *args = line.split()
            if op == "R":
                seq.append(
                    " ".join(
                        [
                            op,
                            *args[:2],
                            *[a[0] + str(int(a[1:]) + n * k) for a in args[2:]],
                            f"Z{hub}",
                        ]
                    )
                )
            else:
                seq.append(" ".join([op, *[str(int(i) + n * k) for i in args]]))
        sections.append(seq)
    program = [str(hub + 1), " ".join(f"Z{n * k}" for k in range(copies)), f"H {hub}"]
    for seq in zip(*sections) if interleaved else sections:
        program.extend(seq)
    return "\n".join(program)


def oracle(block, copies, p):
    ans = np.zeros(5)
    for sign in (1, -1):
        z, *g = dense(block, sign * p)
        ans += 0.5 * np.r_[z**copies, sign * copies * z ** (copies - 1) * np.array(g)]
    return ans


def woven(copies, hubs, seed, *, width=6, counts=None, heavy_last=False):
    rng = random.Random(seed)
    n = copies * width
    programs = []
    blocks = []
    for k in range(copies):
        # Independent random circuit per block. Undo the Clifford gates
        # at the end so a zero-angle binding has a unit response.
        lines = mixed(width, 23 if counts is None else counts[k], seed + k).splitlines()
        for line in reversed(lines[2:]):
            if line[0] != "R":
                lines.append({"S": "D", "D": "S"}.get(line[0], line[0]) + line[1:])
        masks = [rng.randrange(1, 1 << hubs) for _ in range(4)]
        blocks.append(("\n".join(lines), masks))
        sec = []
        for line in lines[2:]:
            op, *args = line.split()
            if op == "R":
                mask = masks[int(args[0])]
                sec.append(
                    " ".join(
                        [
                            op,
                            *args[:2],
                            *[a[0] + str(int(a[1:]) + width * k) for a in args[2:]],
                            *[f"Z{n + j}" for j in range(hubs) if mask >> j & 1],
                        ]
                    )
                )
            else:
                sec.append(" ".join([op, *[str(int(i) + width * k) for i in args]]))
        programs.append(sec[::-1])
    prog = [
        str(n + hubs),
        " ".join(f"Z{width * k}" for k in range(copies)),
        *[f"H {n + j}" for j in range(hubs)],
    ]
    tail = programs.pop(0) if heavy_last else []
    while programs:
        i = rng.randrange(len(programs))
        prog.append(programs[i].pop())
        if not programs[i]:
            programs.pop(i)
    prog.extend(reversed(tail))

    def value(p):
        total = np.zeros(5)
        for j in range(1 << hubs):
            v, g = 1.0, np.zeros(4)
            for block, masks in blocks:
                signs = np.array([(-1) ** (j & mask).bit_count() for mask in masks])
                local = dense(block, p * signs)
                v, g = v * local[0], g * local[0] + v * local[1:] * signs
            total += np.r_[v, g]
        return total / (1 << hubs)

    expected = np.array([value(p) for p in POINTS])
    if n + hubs <= 10:
        test = np.array([dense("\n".join(prog), p) for p in POINTS])
        assert np.max(abs(test - expected)) < 1e-12
    return f"woven-{copies}-{hubs}-{seed}", "\n".join(prog), expected


def cases():
    for row in csv.DictReader((Path(__file__).parent / "hermitian/stress.csv").open()):
        if row["mode"] == "declined":
            n, count, seed = map(int, (row["wires"], row["pulses"], row["seed"]))
            prog = mixed(n, count, seed)
            yield f"prior-{seed}", prog, np.array([dense(prog, p) for p in POINTS])
    rng = random.Random(7817)
    for seed in range(7201, 7265):
        n, count = rng.randrange(5, 13), rng.randrange(24, 45)
        prog = mixed(n, count, seed)
        yield f"fresh-{seed}", prog, np.array([dense(prog, p) for p in POINTS])
    for n, count, seed in [(4, 16, 311), (9, 27, 6150)]:
        block = mixed(n, count, seed)
        for copies in [2] if n == 4 else [1, 2, 4, 8, 16]:
            expected = np.array([oracle(block, copies, p) for p in POINTS])
            for ordered in [True, False] if copies > 1 else [True]:
                prog = controlled(block, copies, not ordered)
                if n * copies <= 9:
                    lines = prog.splitlines()
                    lines[1] = "Z0"
                    lines.extend(f"C {k * n} 0" for k in range(1, copies))
                    test = np.array([dense("\n".join(lines), p) for p in POINTS])
                    assert np.max(abs(test - expected)) < 1e-12
                yield (
                    f"hub-{seed}-{copies}-" + ("block" if ordered else "interleaved"),
                    prog,
                    expected,
                )

    for copies in (1, 4, 12):
        for hubs in (1, 2, 3):
            yield woven(copies, hubs, 8311)


def run(workers, d, profile, fixtures=cases):
    out = csv.writer(sys.stdout, lineterminator="\n")
    if profile:
        out.writerow("case status peak_bits peak_entries work".split())
    else:
        out.writerow(
            "case n rotations active free method trial mode nodes plan_ms reuse_us batch_ms peak_MiB value_error gradient_error".split()
        )
    (d / "p").write_text("\n".join(" ".join(map(str, p)) for p in POINTS * 4))
    for name, prog, expected in fixtures():
        (d / "g").write_text(prog)
        if profile:
            r = subprocess.run(
                [workers[0], d / "g", d / "p"],
                capture_output=True,
                check=True,
                text=True,
            )
            vals = r.stdout.splitlines()[2:]
            if vals:
                got = np.array([list(map(float, line.split()[1:])) for line in vals])
                assert got.shape == (16, 5)
                diff = abs(got - np.tile(expected, (4, 1)))
                assert diff[:, 0].max() < 1e-11 and diff[:, 1:].max() < 1e-10
            lines = r.stderr.splitlines()
            if lines and lines[0].startswith("profile "):
                out.writerow([name, *lines[0].split()[1:]])
            else:
                assert not lines
            continue
        base = None
        for trial in range(len(workers)):
            for w in workers[trial:] + workers[:trial]:
                elapsed, rss, rows = tape.bench.measure([w, d / "g", d / "p"])
                _, rot, active, rank, free, ok, nodes, paths, ns = map(int, rows[0])
                mode = (
                    "declined"
                    if paths == -1
                    else "tape"
                    if paths == -2
                    else "enumerated"
                )
                method = Path(w).parent.name
                ev = eg = us = ""
                if paths != -1:
                    data = np.array(rows[1:])
                    assert data.shape == (16, 6)
                    us = np.median(data[4:, 0]) / 1000
                    diff = abs(data[:, 1:] - np.tile(expected, (4, 1)))
                    ev, eg = diff[:, 0].max(), diff[:, 1:].max()
                    assert ev < 1e-11 and eg < 1e-10, (name, ev, eg)
                    if method == "base":
                        base = data[:, 1:]
                    if method in ("sparse", "grouped", "batch") and base is not None:
                        assert (base.view("uint64") == data[:, 1:].view("uint64")).all()
                else:
                    assert method not in ("sparse", "grouped", "batch") or base is None
                if name.startswith("prior-"):
                    if method == "base":
                        assert paths == -1
                    if method in ("sparse", "grouped", "batch"):
                        assert paths == -2
                out.writerow(
                    [
                        name,
                        int(prog.splitlines()[0]),
                        rot,
                        active,
                        free,
                        method,
                        trial,
                        mode,
                        nodes,
                        ns / 1e6,
                        us,
                        elapsed / 1e6,
                        rss,
                        ev,
                        eg,
                    ]
                )
        sys.stdout.flush()


if __name__ == "__main__":
    profile = sys.argv[1] == "profile"
    with tempfile.TemporaryDirectory() as tmp:
        run(sys.argv[2:] if profile else sys.argv[1:], Path(tmp), profile)
