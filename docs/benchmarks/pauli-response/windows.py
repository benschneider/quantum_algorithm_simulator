"""Deep echoes with overlapping windows. Independent 8x8 operator reference."""

import csv
import os
from pathlib import Path
import sys
import tempfile
import time

from echo import POINTS, bench, fixture, np
from check_reference import dense
import torch

torch.set_num_threads(1)
assert not os.getenv("SHUFFLE") and not os.getenv("ENUMERATE")
P = {
    k: torch.tensor(v, dtype=torch.complex128)
    for k, v in {
        "X": [[0, 1], [1, 0]],
        "Y": [[0, -1j], [1j, 0]],
        "Z": [[1, 0], [0, -1]],
        "I": [[1, 0], [0, 1]],
    }.items()
}
kron = torch.kron


def windows(n, m, k, seed):
    schedule = [e for j in range(m - 1) for _ in range(k) for e in (j, j + 1)]
    return fixture(n, m, 0, seed, schedule)


def reference(model, point, k):
    axes, edges, pulses = model
    p = torch.tensor(point, dtype=torch.float64, requires_grad=True)
    obs = [P[a] for a in axes]
    identity = torch.eye(8, dtype=torch.complex128)
    pairs = [kron(P[a], P[b]) for a, b in edges]
    op = kron(obs[0], obs[1])
    for j in range(len(edges) - 1):
        op = kron(op.contiguous(), obs[j + 2])
        generators = [kron(pairs[j], P["I"]), kron(P["I"], pairs[j + 1])]
        for edge, slot, scale in pulses[2 * k * j : 2 * k * (j + 1)]:
            a = p[slot] * scale / 2
            u = a.cos() * identity - 1j * a.sin() * generators[edge - j]
            op = u @ op @ u.mH
        # This site never interacts again. Trace with the outgoing witness.
        op = torch.einsum("ba,aibj->ij", obs[j], op.reshape(2, 4, 2, 4)) / 2
    v = torch.trace(op @ kron(obs[-2], obs[-1])) / 4
    assert abs(v.imag.item()) < 2e-12
    v.real.backward()
    return np.array([v.real.item(), *p.grad.tolist()])


def check():
    worst = 0.0
    for k in (1, 4, 16):
        program, model, _ = windows(12, 3, k, 1259)
        for p in POINTS:
            err = np.max(abs(dense(program, p) - reference(model, p, k)))
            assert err < 2e-12
            worst = max(worst, err)
    print("full state, max absolute difference", worst, file=sys.stderr)


def run(workers, tmp, refs):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n seed edges pairs_per_window method trial gates rotations active rank free consistent nodes paths plan_ms reused_us wall_ms peak_MiB value_error gradient_error".split()
    )
    refs.writerow(
        [
            "n",
            "seed",
            "edges",
            "pairs_per_window",
            "binding",
            "expectation",
            *[f"g{i}" for i in range(8)],
        ]
    )
    cases = [(4096, 311, 64, k) for k in (1, 2, 3, 4)] + [
        (4096, 311, 32, 8),
        (4096, 311, 16, 16),
        (8192, 809, 64, 4),
        (8192, 1259, 32, 8),
    ]
    bindings = POINTS + [POINTS[1] * 0.2]
    (tmp / "points").write_text("\n".join(" ".join(map(str, p)) for p in bindings * 8))
    for case in cases:
        n, seed, m, k = case
        program, model, _ = windows(n, m, k, seed)
        (tmp / "gates").write_text(program)
        expected = np.array([reference(model, p, k) for p in bindings])
        for b, row in enumerate(expected):
            refs.writerow([*case, b, *row])
        for trial in range(5):
            for i in (trial % 2, 1 - trial % 2):
                start = time.perf_counter()
                _, rss, rows = bench.measure(
                    [workers[i], tmp / "gates", tmp / "points"]
                )
                wall = 1000 * (time.perf_counter() - start)
                h = list(map(int, rows[0]))
                rotations = 2 * k * (m - 1)
                assert h[1:6] == [rotations, rotations, m, rotations - m, 1]
                us = ev = eg = ""
                if h[-2] == -1:
                    assert i == 0 and k >= 4 and len(rows) == 1
                else:
                    vals = np.array(rows[1:])
                    assert vals.shape == (32, 10)
                    us = np.median(vals[4:, 0]) / 1000
                    err = np.abs(vals[:, 1:] - np.tile(expected, (8, 1)))
                    ev, eg = err[:, 0].max(), err[:, 1:].max()
                    assert ev < 1e-11 and eg < 1e-10
                out.writerow(
                    [
                        *case,
                        ["original", "temporal"][i],
                        trial,
                        *h[:-1],
                        h[-1] / 1e6,
                        us,
                        wall,
                        rss,
                        ev,
                        eg,
                    ]
                )
                sys.stdout.flush()


if __name__ == "__main__":
    check()
    with tempfile.TemporaryDirectory() as tmp, open(sys.argv[3], "w") as f:
        run(sys.argv[1:3], Path(tmp), csv.writer(f, lineterminator="\n"))
