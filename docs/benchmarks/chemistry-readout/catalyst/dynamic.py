"""Time native static and incremental planning and verify with Qulacs."""

import csv
import random
import subprocess
import sys
import tempfile
from itertools import product
from pathlib import Path

import numpy as np
from qulacs import QuantumState
from qulacs.gate import PauliRotation
from sector_bridge import lift

MODES = ("static", "dynamic", "reserved")
FIELDS = "plan_s prefix_s prefix_rank prefix_MiB total_s final_rank final_MiB entries sample_s sample_MiB".split()


def circuit(width, rank, final, position, seed):
    rng = np.random.default_rng(seed)
    origin = int(rng.integers(1, 1 << width))
    perm = rng.permutation(width)
    rows = []
    for i in range(final):
        m = (1 << i) | (int(rng.integers(1 << (width - i - 1))) << (i + 1))
        rows.append(sum(1 << int(perm[j]) for j in range(width) if (m >> j) & 1))

    def combination(n):
        v = 0
        mask = int(rng.integers(1 << n))
        for i in range(n):
            if mask >> i & 1:
                v ^= rows[i]
        return v

    def gate(x):
        return x, int(rng.integers(1, 1 << width)), rng.uniform(-3.0, 3.0)

    # Keep the remaining gates and their parameters fixed when moving the growth block.
    begin = [gate(r) for r in rows[:rank]]
    growth = [gate(r) for r in rows[rank:]]
    body = [gate(combination(rank)) for _ in range(192 if width >= 18 else 32)]
    tail = [gate(combination(final)) for _ in range(12)]
    split = len(begin) + position
    return origin, split, begin + body[:position] + growth + body[position:] + tail


def input_file(file, width, origin, split, gates):
    with open(file, "w") as f:
        print(width, origin, split, file=f)
        for g in gates:
            print(*g, file=f)


def parse(buf, width):
    rank, origin = map(int, np.frombuffer(buf, dtype="<u8", count=2))
    basis = np.frombuffer(buf, dtype="<u8", count=rank, offset=16)
    start = 16 + 8 * rank
    compact = np.frombuffer(buf, dtype="<c16", count=1 << rank, offset=start)
    full = np.zeros(1 << width, dtype=complex)
    full[lift(basis, origin)] = compact
    return full, buf[start + compact.nbytes :]


def verify(exe, file, width, origin, gates, modes=MODES):
    trace = width < 16
    states = {
        mode: memoryview(
            subprocess.check_output([exe, file, mode, "trace" if trace else "final"])
        )
        for mode in modes
    }
    ref = QuantumState(width)
    ref.set_computational_basis(origin)
    worst = 0.0
    for k, (x, z, a) in enumerate(gates):
        ids = [(0, 1, 3, 2)[((x >> j) & 1) + 2 * ((z >> j) & 1)] for j in range(width)]
        sites = [j for j, v in enumerate(ids) if v]
        PauliRotation(sites, [ids[j] for j in sites], -a).update_quantum_state(ref)
        if trace or k + 1 == len(gates):
            target = ref.get_vector()
            for m in modes:
                full, states[m] = parse(states[m], width)
                err = np.linalg.norm(full - target)
                assert err < 1e-12
                worst = max(worst, err)
    cdf = np.cumsum(target.real**2 + target.imag**2)
    for buf in states.values():
        assert len(buf) == 4096 * 16
        shots = np.frombuffer(buf, dtype="<u8", count=4096)
        draws = np.frombuffer(buf, dtype="<f8", offset=4096 * 8)
        assert np.array_equal(
            shots, np.searchsorted(cdf, draws * cdf[-1], side="right")
        )
    assert all(buf == states[modes[0]] for buf in states.values())
    return worst


def checks(exe, file):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "rank",
            "final",
            "position",
            "seed",
            "steps",
            "states_checked",
            "max_error",
        ]
    )
    small = product(
        ((8, 0, 0), (8, 0, 5), (12, 4, 7), (12, 5, 12)), (0, 16, 32), (311, 312, 313)
    )
    large = product(
        ((18, 12, 18), (18, 17, 18), (18, 18, 18)), (0, 96, 192), (311, 312, 313)
    )
    for (w, r, f), p, s in [*small, *large]:
        origin, split, gates = circuit(w, r, f, p, s)
        input_file(file, w, origin, split, gates)
        err = verify(exe, file, w, origin, gates)
        out.writerow([w, r, f, p, s, len(gates), len(gates) if w < 18 else 1, err])


def timings(exe, file):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["rank", "position", "seed", "rep", "mode", *FIELDS])
    jobs = list(product((12, 17, 18), (0, 96, 192), (311, 312, 313), range(3), MODES))
    random.Random(311).shuffle(jobs)
    for r, p, s, rep, m in jobs:
        input_file(file, 18, *circuit(18, r, 18, p, s))
        row = (
            subprocess.check_output([exe, file, m, "timing"], text=True)
            .strip()
            .split(",")
        )
        assert len(row) == len(FIELDS)
        out.writerow([r, p, s, rep, m, *row])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        {"time": timings, "check": checks}[sys.argv[2]](
            sys.argv[1], Path(tmp) / "gates"
        )
