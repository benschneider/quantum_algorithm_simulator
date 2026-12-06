"""Independent Qulacs and logical checks of encoded parity distributions."""

import csv
import json
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import numpy as np
from qulacs import QuantumState, gate


def run(exe, n, gates, parities, points, rate=0):
    with tempfile.TemporaryDirectory() as d:
        g, m, p = [Path(d) / name for name in ("g", "m", "p")]
        g.write_text("\n".join([str(n), "Z0", *gates]))
        m.write_text("".join(" ".join(map(str, w)) + "\n" for w in parities))
        np.savetxt(p, points)
        result = subprocess.run(
            [exe, g, str(points.shape[1]), "joint", m, p, str(rate)],
            capture_output=True,
            check=True,
            text=True,
        )
        groups, *tables = map(json.loads, result.stdout.splitlines())
        times = list(map(int, result.stderr.split()[1::2]))
        return groups, tables, times


def encoded(n, bridge):
    rng = np.random.default_rng(36200 + n)
    # Map each logical X and Z through a random CNOT encoding. No
    # encoding gates are given to the planner. E preserves the input.
    x = np.eye(n, dtype=np.uint8)
    z = x.copy()
    for _ in range(10 * n):
        a, b = rng.choice(n, 2, replace=False)
        x[:, b] ^= x[:, a]
        z[:, a] ^= z[:, b]
    assert np.array_equal(x @ z.T % 2, np.eye(n))
    logical = []
    for i in range(0, n, 2):
        logical.extend(
            [("X", [i]), ("X", [i + 1]), ("X", [i, i + 1]), ("Z", [i]), ("X", [i])]
        )
    if bridge:
        logical.append(("X", [1, 2]))
    gates = []
    for j, (a, sites) in enumerate(logical):
        sites = np.flatnonzero(
            np.bitwise_xor.reduce((x if a == "X" else z)[sites], axis=0)
        )
        gates.append(f"R {j} 1 " + " ".join(f"{a}{i}" for i in sites))
    parity = [list(map(int, np.flatnonzero(v))) for v in z]
    return gates, parity, logical


def physical(n, gates, parities, angles, rate=0):
    q = QuantumState(n)
    for line in gates:
        name, j, *args = line.split()
        if name == "R":
            k, *s = args
            g = gate.PauliRotation(
                [int(w[1:]) for w in s],
                ["IXYZ".index(w[0]) for w in s],
                -float(k) * angles[int(j)],
            )
        else:
            g = dict(C=gate.CNOT, H=gate.H, D=gate.Sdag, S=gate.S, X=gate.X)[name](
                int(j), *map(int, args)
            )
        g.update_quantum_state(q)
    prob = abs(q.get_vector()) ** 2
    idx = np.arange(len(prob))
    if rate:
        for j in range(n):
            prob = (1 - rate) * prob + rate * prob[idx ^ (1 << j)]
    y = np.zeros_like(idx)
    for j, row in enumerate(parities):
        for w in row:
            y ^= ((idx >> w) & 1) << j
    return np.bincount(y, prob, minlength=2 ** len(parities))


def expand(groups, tables):
    idx = np.arange(2 ** sum(map(len, groups)))
    p = np.ones(len(idx))
    for g, t in zip(groups, tables, strict=True):
        y = sum(((idx >> r) & 1) << k for k, r in enumerate(g))
        p *= np.array(t)[y]
    return p


def connected(n, gates):
    sets = [{i} for i in range(n)]
    for line in gates:
        ws = [int(x[1:]) for x in line.split()[3:]]
        u = set.union(*(sets[w] for w in ws))
        for w in u:
            sets[w] = u
    return len(sets[0]) == n


def check(exe):
    out.writerow(
        "width bridge groups largest moments build_ms eval_us logical_error physical_error".split()
    )
    for n in (8, 12, 18, 32, 64, 128):
        for bridge in (0, 1):
            gates, parity, logical = encoded(n, bridge)
            assert connected(n, gates)
            pts = np.random.default_rng(36201 + n).uniform(-2, 2, (64, len(gates)))
            times = []
            for _ in range(7):
                groups, tables, t = run(exe, n, gates, parity, pts)
                times.append(t)
            expected = [list(range(i, i + 2)) for i in range(0, n, 2)]
            if bridge:
                expected[:2] = [list(range(4))]
            assert groups == expected
            err = 0.0
            for v, ts in zip(pts, tables):
                for g, table in zip(groups, ts):
                    seq = []
                    for j, (axis, sites) in enumerate(logical):
                        if sites[0] in g:
                            seq.append(
                                f"R {j} 1 "
                                + " ".join(f"{axis}{g.index(i)}" for i in sites)
                            )
                    r = physical(len(g), seq, [[i] for i in range(len(g))], v)
                    err = max(err, np.max(abs(table - r)))
            full = 0.0
            if n <= 18:
                for v, ts in zip(pts[:4], tables[:4]):
                    full = max(
                        full,
                        np.max(abs(expand(groups, ts) - physical(n, gates, parity, v))),
                    )
            assert max(err, full) < 1e-11
            build, elapsed = map(statistics.median, zip(*times))
            out.writerow(
                [
                    n,
                    bridge,
                    len(groups),
                    max(map(len, groups)),
                    sum(2 ** len(g) - 1 for g in groups),
                    build / 1e6,
                    elapsed / 1000 / len(pts),
                    err,
                    full if n <= 18 else "",
                ]
            )


def mixed(exe):
    rng = np.random.default_rng(36202)
    out.writerow("width trial rotations rate groups moments max_error".split())
    for n in (4, 8, 12):
        for trial in range(32):
            gates = []
            count = trial % 9
            for j in range(2 * n + count):
                a, b = rng.choice(n, 2, replace=False)
                gates.append(
                    rng.choice([f"H {a}", f"S {a}", f"D {a}", f"C {a} {b}", f"X {a}"])
                )
                if j < count:
                    wire = rng.choice(n, rng.integers(1, 4), replace=False)
                    gates.append(
                        f"R {j % 3} -0.75 "
                        + " ".join(f"{rng.choice(list('XYZ'))}{w}" for w in wire)
                    )
            parity = [
                list(map(int, rng.choice(n, rng.integers(1, 4), replace=False)))
                for _ in range(6)
            ]
            pts = rng.uniform(-3, 3, (4, 3))
            for rate in (0, 0.01):
                groups, tables, _ = run(exe, n, gates, parity, pts, rate)
                err = max(
                    np.max(
                        abs(expand(groups, ts) - physical(n, gates, parity, v, rate))
                    )
                    for ts, v in zip(tables, pts)
                )
                assert err < 1e-11
                out.writerow(
                    [
                        n,
                        trial,
                        count,
                        rate,
                        len(groups),
                        sum(2 ** len(g) - 1 for g in groups),
                        err,
                    ]
                )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    {"check": check, "mixed": mixed}[sys.argv[2]](Path(sys.argv[1]).resolve())
