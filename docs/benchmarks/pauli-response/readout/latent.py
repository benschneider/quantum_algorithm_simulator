"""Recover independent latent contributions with physical output rows only."""

import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from joint import encoded, physical, np
from joint_sampling import sample


def pack(words):
    return sum(v << (64 * j) for j, v in enumerate(words))


def run(exe, n, gates, parities, points, uniform=False):
    with tempfile.TemporaryDirectory() as d:
        g, m, p = [Path(d) / name for name in ("g", "m", "p")]
        g.write_text("\n".join([str(n), "Z0", *gates]))
        m.write_text("".join(" ".join(map(str, row)) + "\n" for row in parities))
        np.savetxt(p, points)
        lines = subprocess.check_output(
            [exe, g, str(points.shape[1]), "uniform" if uniform else "linear", m, p],
            text=True,
        ).splitlines()
    if lines == ["null"]:
        return None
    fair = int(lines.pop(0)) if uniform else 0
    offset, basis, *tables = map(json.loads, lines)
    result = pack(offset), [[pack(m) for m in group] for group in basis], tables
    return (fair, *result) if uniform else result


def addresses(b):
    v = [0]
    for m in b:
        v.extend([x ^ m for x in v])
    return v


def expand(n, offset, basis, tables):
    p = np.zeros(1 << n)
    p[offset] = 1
    idx = np.arange(len(p))
    for b, t in zip(basis, tables, strict=True):
        p = sum(q * p[idx ^ v] for q, v in zip(t, addresses(b), strict=True))
    return p


def check(exe):
    out.writerow(
        "width bridge factors largest moments logical_error physical_error".split()
    )
    for n in (8, 12, 18, 32, 64, 128):
        for bridge in (0, 1):
            g, decode, logical = encoded(n, bridge)
            pts = np.random.default_rng(36501 + n).uniform(-2, 2, (32, len(g)))
            rows = [[j] for j in range(n)]
            offset, basis, tables = run(exe, n, g, rows, pts)
            assert offset == 0
            masks = [sum(1 << w for w in row) for row in decode]
            factors = []
            found = set()
            for b in basis:
                sites = [
                    j
                    for j, m in enumerate(masks)
                    if any((x & m).bit_count() % 2 for x in b)
                ]
                idx = [
                    sum(
                        ((x & masks[j]).bit_count() % 2) << k
                        for k, j in enumerate(sites)
                    )
                    for x in addresses(b)
                ]
                assert sorted(idx) == list(range(2 ** len(sites)))
                seq = []
                for j, (a, ws) in enumerate(logical):
                    if ws[0] in sites:
                        seq.append(
                            f"R {j} 1 " + " ".join(f"{a}{sites.index(w)}" for w in ws)
                        )
                factors.append((sites, idx, seq))
                found.add(tuple(sites))
            expected = {(i, i + 1) for i in range(4 if bridge else 0, n, 2)}
            if bridge:
                expected.add((0, 1, 2, 3))
            assert found == expected and len(found) == len(basis)
            el = ep = 0.0
            for i, (p, ts) in enumerate(zip(pts, tables)):
                for t, (sites, idx, seq) in zip(ts, factors):
                    k = len(sites)
                    ref = physical(k, seq, [[s] for s in range(k)], p)
                    el = max(el, np.max(abs(t - ref[idx])))
                if n <= 18 and i < 4:
                    ep = max(
                        ep,
                        np.max(
                            abs(expand(n, offset, basis, ts) - physical(n, g, rows, p))
                        ),
                    )
            assert max(ep, el) < 1e-11
            out.writerow(
                [
                    n,
                    bridge,
                    len(basis),
                    max(map(len, basis)),
                    sum(2 ** len(b) - 1 for b in basis),
                    el,
                    ep if n <= 18 else "",
                ]
            )


def mixed(exe):
    rng = np.random.default_rng(36502)
    out.writerow("width trial rows factors moments offset error".split())
    for n in (4, 8, 12):
        for trial in range(32):
            gates = []
            undo = []
            for j in range(12):
                a, b = rng.choice(n, 2, replace=False)
                x = rng.choice([f"H {a}", f"S {a}", f"D {a}", f"C {a} {b}", f"X {a}"])
                gates.append(x)
                undo.append({"S": "D", "D": "S"}.get(x[0], x[0]) + x[1:])
                if j <= trial % 11:
                    gates.append(
                        f"R {j % 4} -0.75 {rng.choice(list('XYZ'))}{a} {rng.choice(list('XYZ'))}{b}"
                    )
            gates.extend(undo[::-1])
            gates += [f"X {w}" for w in rng.choice(n, n // 2, replace=False)]
            rows = [
                list(map(int, rng.choice(n, rng.integers(1, n), replace=False)))
                for _ in range(6)
            ]
            pts = rng.uniform(-2, 2, (8, 4))
            offset, basis, ts = run(exe, n, gates, rows, pts)
            err = max(
                np.max(
                    abs(
                        expand(len(rows), offset, basis, t)
                        - physical(n, gates, rows, p)
                    )
                )
                for t, p in zip(ts, pts)
            )
            assert err < 1e-11
            out.writerow(
                [
                    n,
                    trial,
                    len(rows),
                    len(basis),
                    sum(2 ** len(b) - 1 for b in basis),
                    offset,
                    err,
                ]
            )


def bench(exe):
    out.writerow(
        "width bridge rate trial count build_ns prep_ns sample_ns digest rss factors rank_max moments direct_groups lookup_bytes".split()
    )
    for n in (32, 64, 128):
        for bridge in (0, 1):
            g, _, _ = encoded(n, bridge)
            rows = [[j] for j in range(n)]
            a = np.random.default_rng(36503 + n).uniform(-2, 2, len(g))
            for rate in (0, 0.01):
                digest = None
                for trial in range(7):
                    count = 65536
                    v, rss, lines = sample(
                        exe, n, g, rows, a, rate, count, "linear_bench", 1 << 20
                    )
                    if digest is None:
                        digest = v[-1]
                    assert v[-1] == digest
                    out.writerow(
                        [
                            n,
                            bridge,
                            rate,
                            trial,
                            count,
                            *v,
                            rss,
                            *map(int, lines[0].split()),
                        ]
                    )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    {"check": check, "mixed": mixed, "bench": bench}[sys.argv[2]](
        Path(sys.argv[1]).resolve()
    )
