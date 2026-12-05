"""Scrambled Bell echo with a connected string of noncommuting rotations."""

import os
import csv
from pathlib import Path
import random
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "maxcut"))
from network_sweep import bench, np, run  # noqa: E402

POINTS = [
    np.zeros(8),
    np.array([0.11, -0.21, 0.15, 0.27, -0.09, 0.18, -0.16, 0.2]),
    np.array([-0.19, 0.17, 0.27, -0.18, 0.23, -0.25, 0.13, -0.12]),
]
CASES = (
    [(256, 48, 8), (1024, 128, 8)]
    + [(4096, 128, k) for k in (0, 4, 8, 12, 14, 16, 32, 64, 128)]
    + [(8192, 192, 8), (8192, 192, 192)]
)


def fixture(n, m, k, seed=311, schedule=None):
    rng = random.Random(seed)
    half = n // 2
    prefix = []
    x = [False] * n
    z = [False] * n
    z[0] = True

    def h(i):
        x[i], z[i] = z[i], x[i]
        prefix.append(f"H {i}")

    def cx(i, j):
        x[j] ^= x[i]
        z[i] ^= z[j]
        prefix.append(f"C {i} {j}")

    for i in range(half):
        h(i)
        cx(i, i + half)
    for _ in range(28):
        for i in range(n):
            if rng.getrandbits(1):
                h(i)
            if rng.getrandbits(1):
                prefix.append(f"S {i}")
                z[i] ^= x[i]
        for start in (0, half):
            wires = list(range(start, start + half))
            rng.shuffle(wires)
            for i, j in zip(wires[::2], wires[1::2]):
                cx(i, j)
    witness = ["IXZY"[int(a) + 2 * int(b)] for a, b in zip(x, z, strict=True)]
    chosen = rng.sample([i for i in range(half) if witness[i] != "I"], m + 1)
    axes = [witness[i] for i in chosen]
    # Each string anticommutes with the witness at its first site and
    # with both adjacent strings. Edge order forms a connected circuit.
    paulis = [({"X": "Y", "Y": "Z", "Z": "X"}[axes[j]], axes[j + 1]) for j in range(m)]
    pulses = []
    program = []
    order = list(range(m)) + list(range(k)) if schedule is None else list(schedule)
    if os.getenv("SHUFFLE"):
        rng.shuffle(order)
    for edge in order:
        scale = rng.choice([-1, 1]) * (0.5 + rng.randrange(17) / 16)
        slot = rng.randrange(8)
        a, b = paulis[edge]
        pulses.append((edge, slot, scale))
        program.append(f"R {slot} {scale} {a}{chosen[edge]} {b}{chosen[edge + 1]}")
    inverse = [("D" + s[1:] if s[0] == "S" else s) for s in reversed(prefix)]
    return (
        "\n".join([str(n), "Z0", *prefix, *program, *inverse]),
        (axes, paulis, pulses),
        sum(x != "I" for x in witness),
    )


def reference(model, p):
    """Normalized trace of E† O E O on the maximally mixed first half."""
    import torch

    torch.set_num_threads(1)
    P = dict(
        X=np.array([[0, 1], [1, 0]]),
        Y=np.array([[0, -1j], [1j, 0]]),
        Z=np.diag([1, -1]),
    )
    axes, paulis, pulses = model
    point = torch.tensor(p, requires_grad=True, dtype=torch.float64)
    weights = [torch.ones(1, dtype=torch.complex128) for _ in paulis]
    sites = [[] for _ in axes]
    sizes = [0] * len(paulis)
    for e, slot, scale in pulses:
        angle = point[slot] * scale / 2
        weights[e] = torch.cat(
            [weights[e] * angle.cos(), weights[e] * (-1j * angle.sin())]
        )
        for i in (0, 1):
            sites[e + i].append((i, 1 << sizes[e], P[paulis[e][i]]))
        sizes[e] += 1
    vec = torch.ones(1, dtype=torch.complex128)
    for i, axis in enumerate(axes):
        nl = (1 << sizes[i - 1]) if i else 1
        nr = (1 << sizes[i]) if i < len(paulis) else 1
        ops = np.empty((nl, nr, 2, 2), complex)
        for left in range(nl):
            for r in range(nr):
                mat = np.eye(2, dtype=complex)
                for side, bit, op in sites[i]:
                    if (left if side else r) & bit:
                        mat = op @ mat
                ops[left, r] = mat
        conjugated = P[axis] @ ops @ P[axis]
        transfer = np.einsum("lrij,abij->larb", ops.conj(), conjugated) / 2
        vec = vec @ torch.from_numpy(transfer.reshape(nl * nl, nr * nr))
        if i < len(paulis):
            w = weights[i]
            vec = vec * (w.conj()[:, None] * w[None, :]).flatten()
    assert abs(vec[0].imag.item()) < 1e-12
    value = vec[0].real
    value.backward()
    return np.array([value.item(), *point.grad.tolist()])


def main(worker, tmp, refs):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n edges repeats witness_weight trial gates rotations active rank free consistent nodes paths plan_ms reused_us wall_ms peak_MiB max_value_error max_gradient_error".split()
    )
    refs.writerow(
        [
            "n",
            "edges",
            "repeats",
            "binding",
            "expectation",
            *[f"g{i}" for i in range(8)],
        ]
    )
    for n, m, k in CASES:
        fixture_text, model, weight = fixture(n, m, k)
        (tmp / "gates").write_text(fixture_text)
        expected = np.array([reference(model, p) for p in POINTS])
        assert np.all(np.isfinite(expected))
        for b, row in enumerate(expected):
            refs.writerow([n, m, k, b, *row])
        repeats = 10
        (tmp / "points").write_text(
            "\n".join(" ".join(map(str, p)) for p in POINTS * repeats)
        )
        for trial in range(3):
            t = time.perf_counter()
            _, rss, rows = bench.measure([worker, tmp / "gates", tmp / "points"])
            wall = 1000 * (time.perf_counter() - t)
            header = list(map(int, rows[0]))
            assert header[1:6] == [m + k, m + k, m, k, 1]
            if header[-2] == -1:
                assert os.getenv("ENUMERATE") and k >= 16
                assert len(rows) == 1
                ms = ev = eg = ""
            else:
                vals = np.array(rows[1:])
                assert vals.shape == (len(POINTS) * repeats, 10)
                ms = np.median(vals[len(POINTS) :, 0]) / 1000
                diffs = np.abs(vals[:, 1:] - np.tile(expected, (repeats, 1)))
                ev, eg = diffs[:, 0].max(), diffs[:, 1:].max()
                assert ev < 1e-11 and eg < 1e-10, (n, m, k, ev, eg)
            out.writerow(
                [
                    n,
                    m,
                    k,
                    weight,
                    trial,
                    *header[:-1],
                    header[-1] / 1e6,
                    ms,
                    wall,
                    rss,
                    ev,
                    eg,
                ]
            )
            sys.stdout.flush()


if __name__ == "__main__":
    mode, path, *args = sys.argv[1:]
    if mode == "build":
        d = Path(path)
        d.mkdir(exist_ok=True, parents=True)
        run.build(d, HERE / "worker.rs")
    elif mode == "trials":
        with tempfile.TemporaryDirectory() as tmp, open(args[0], "w") as f:
            main(Path(path), Path(tmp), csv.writer(f, lineterminator="\n"))
    else:
        raise ValueError(mode)
