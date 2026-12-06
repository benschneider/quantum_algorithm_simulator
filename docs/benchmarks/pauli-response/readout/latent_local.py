"""Check projected phase-sensitive measurements against logical and physical Qulacs."""

import csv
from pathlib import Path
import sys
from functools import reduce
from operator import xor
import numpy as np
from latent_phase import hidden
from latent import run, addresses, expand
from latent_compare import dual, project, bits
from joint import physical
from joint_sampling import sample


def prepare(n, k, bridge, trial):
    g, seq, inv = hidden(n, bridge, trial)
    rng = np.random.default_rng(37401 + n * 1000 + k * 10 + trial)
    # CZ dressing fixes the input but changes the input-frame Pauli phases.
    prefix = []
    for i in range(n - 1):
        prefix.extend([f"H {i}", f"C {i + 1} {i}", f"H {i}"])
    shift = sum(1 << int(i) for i in rng.choice(n, n // 2, replace=False))
    g = prefix + g + [f"X {j}" for j in bits(shift)]
    rows = (
        [[i] for i in range(k)]
        if trial % 2 == 0
        else [list(map(int, rng.choice(n, 3, replace=False))) for _ in range(k)]
    )
    masks = [sum(1 << i for i in row) for row in rows]
    # dual(inv,n) returns rows of inverse transpose, i.e. forward columns.
    cols = [project(v, masks) for v in dual(inv, n)]
    anchor = np.array([np.pi / 2 if len(ws) == 1 else 0 for a, ws in seq])
    pts = np.concatenate(
        [
            anchor[None],
            anchor[None] + rng.uniform(-0.25, 0.25, (1, len(seq))),
            rng.uniform(-2, 2, (6, len(seq))),
        ]
    )
    blocks = []
    end = 2 * (bridge + 1)
    for sites in [list(range(end))] + [[i, i + 1] for i in range(end, n, 2)]:
        loc = [f"H {j}" for j in range(len(sites))]
        for i, (a, ws) in enumerate(seq):
            if ws[0] in sites:
                loc.append(f"R {i} 1 " + " ".join(f"{a}{sites.index(j)}" for j in ws))
        vs = addresses([cols[i] for i in sites])
        table = {v: np.zeros(len(pts)) for v in vs}
        for q, p in enumerate(pts):
            dist = physical(len(sites), loc, [[j] for j in range(len(sites))], p)
            for v, m in zip(vs, dist):
                table[v][q] += m
        if len(table) > 1:
            blocks.append(table)
    return g, rows, pts, project(shift, masks), blocks


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width outputs bridge trial factors moments logical_error physical_error".split()
    )
    for n in (16, 32, 64, 128):
        for k in (8, 13, n - 1):
            for bridge in (0, 1):
                for trial in range(4):
                    g, rows, pts, shift, blocks = prepare(n, k, bridge, trial)
                    fair, offset, basis, tables = run(exe, n, g, rows, pts, True)
                    assert fair == 0
                    # At the anchor every logical bit is zero. Thus a
                    # factor's offset can be fixed without its decoder.
                    err = full = 0.0
                    fixed = offset
                    for j, b in enumerate(basis):
                        vs = addresses(b)
                        ts = np.array([t[j] for t in tables]).T
                        zero = vs[np.argmax(ts[:, 0])]
                        fixed ^= zero
                        t = {v ^ zero: x for v, x in zip(vs, ts)}
                        matches = [
                            (max(np.max(abs(t[v] - u[v])) for v in t), i)
                            for i, u in enumerate(blocks)
                            if u.keys() == t.keys()
                        ]
                        assert matches, (n, k, bridge, trial, len(t))
                        e, i = min(matches)
                        blocks.pop(i)
                        err = max(err, e)
                    assert not blocks and fixed == shift
                    if n == 16:
                        for p, t in zip(pts[:3], tables):
                            full = max(
                                full,
                                max(
                                    abs(
                                        expand(k, offset, basis, t)
                                        - physical(n, g, rows, p)
                                    )
                                ),
                            )
                    assert max(err, full) < 1e-11
                    out.writerow(
                        [
                            n,
                            k,
                            bridge,
                            trial,
                            len(basis),
                            sum((1 << len(b)) - 1 for b in basis),
                            err,
                            full if n == 16 else "",
                        ]
                    )


def bench(exe, old):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "outputs engine trial planned build_ns prep_ns sample_ns digest rss factors largest moments direct_groups lookup".split()
    )
    g, seq, _ = hidden(128, 0, 0)
    p = np.random.default_rng(37402).uniform(-1, 1, len(seq))
    for k in (4, 8, 10, 13, 32, 64, 127, 128):
        rows = [[j] for j in range(k)]
        versions = [("old", old), ("new", exe)]
        for name, e in versions.copy():
            if run(e, 128, g, rows, p[None], True) is None:
                versions.remove((name, e))
                out.writerow([k, name, 0, 0] + [""] * 10)
        digests = {}
        for trial in range(7):
            for name, e in versions:
                v, rss, lines = sample(
                    e, 128, g, rows, p, 0.01, 65536, "uniform_bench", 1 << 20
                )
                assert digests.setdefault(name, v[-1]) == v[-1]
                out.writerow([k, name, trial, 1, *v, rss, *map(int, lines[0].split())])
            versions.reverse()
        if k in (4, 128):
            assert digests["old"] == digests["new"]


def shots(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("outputs budget rate probes max_error band".split())
    for k in (13, 64, 127):
        g, rows, pts, shift, blocks = prepare(128, k, 1, 1)
        probes = [1 << i for i in range(k)] + [
            (1 << i) ^ (1 << ((i + 1) % k)) for i in range(k)
        ]
        for rate in (0, 0.01):
            for budget in (0, 1 << 20):
                _, _, lines = sample(
                    exe, 128, g, rows, pts[1], rate, 65536, "uniform_raw", budget
                )
                vals = np.array(
                    [list(map(int, line.split())) for line in lines], dtype=np.uint64
                )
                err = frac = 0.0
                for w in probes:
                    phys = reduce(
                        xor, [sum(1 << j for j in rows[i]) for i in bits(w)], 0
                    )
                    ref = (1 - 2 * rate) ** phys.bit_count() * (-1) ** (
                        (w & shift).bit_count() % 2
                    )
                    for block in blocks:
                        ref *= sum(
                            v[1] * (-1) ** ((w & m).bit_count() % 2)
                            for m, v in block.items()
                        )
                    signs = np.zeros(len(vals), dtype=np.uint64)
                    for i in range(vals.shape[1]):
                        signs ^= vals[:, i] & np.uint64((w >> (64 * i)) % (1 << 64))
                    diff = abs(1 - 2 * (np.bitwise_count(signs) % 2).mean() - ref)
                    err = max(err, diff)
                    frac = max(
                        frac,
                        diff
                        / (np.sqrt(48 * (1 - ref**2) / len(vals)) + 32 / len(vals)),
                    )
                assert frac < 1
                out.writerow([k, budget, rate, len(probes), err, frac])


if __name__ == "__main__":
    e = Path(sys.argv[1]).resolve()
    if sys.argv[2] == "bench":
        bench(e, Path(sys.argv[3]).resolve())
    else:
        {"check": check, "shots": shots}[sys.argv[2]](e)
