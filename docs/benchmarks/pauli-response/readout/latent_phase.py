"""Hidden phase-sensitive blocks with no explicit encoding network."""

import csv
from pathlib import Path
import random
import sys
import numpy as np
from latent import run, expand, addresses
from latent_compare import bits, project, combine
from latent_diagnosis import fixture as encoder
from latent_uniform import fixture
from joint import physical
from joint_sampling import sample


def hidden(n, bridge, trial):
    rng = random.Random(37300 + n * 100 + trial)
    _, cols, inv, _ = encoder(rng, n)
    logical = []
    for i in range(0, n, 2):
        logical.extend([("Z", [i]), ("Z", [i + 1]), ("Z", [i, i + 1])])
    if bridge:
        for i in range(1, 2 * bridge, 2):
            logical.append(("Z", [i, i + 1]))
    logical.extend(("X", [i]) for i in range(n))
    g = [f"H {j}" for j in range(n)]
    for i, (a, ws) in enumerate(logical):
        m = combine(cols if a == "X" else inv, sum(1 << j for j in ws))
        g.append(f"R {i} 1 " + " ".join(f"{a}{j}" for j in bits(m)))
    return g, logical, inv


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width trial bridges planned largest moments logical_error physical_error".split()
    )
    for n in (8, 16, 32, 64, 128):
        for trial in range(4):
            for bridge in (0, 1, 2, 6) if n >= 16 else (0, 1, 2):
                g, logical, inv = hidden(n, bridge, trial)
                pts = np.random.default_rng(37301 + n + trial).uniform(
                    -2, 2, (8, len(logical))
                )
                rows = [[j] for j in range(n)]
                result = run(exe, n, g, rows, pts, uniform=True)
                if bridge == 6:
                    assert result is None
                    out.writerow([n, trial, bridge, 0, "", "", "", ""])
                    continue
                fair, offset, basis, tables = result
                assert fair == offset == 0
                groups = []
                for b in basis:
                    sites = [
                        j
                        for j, m in enumerate(inv)
                        if any((x & m).bit_count() % 2 for x in b)
                    ]
                    idx = [project(x, [inv[j] for j in sites]) for x in addresses(b)]
                    assert sorted(idx) == list(range(1 << len(sites)))
                    seq = [f"H {j}" for j in range(len(sites))]
                    for i, (a, ws) in enumerate(logical):
                        if ws[0] in sites:
                            seq.append(
                                f"R {i} 1 "
                                + " ".join(f"{a}{sites.index(j)}" for j in ws)
                            )
                    groups.append((sites, seq, idx))
                k = 2 * (bridge + 1)
                assert sorted(x[0] for x in groups) == [list(range(k))] + [
                    [i, i + 1] for i in range(k, n, 2)
                ]
                err = full = 0.0
                for t, (p, ts) in enumerate(zip(pts, tables)):
                    for (sites, seq, idx), table in zip(groups, ts):
                        ref = physical(
                            len(sites), seq, [[j] for j in range(len(sites))], p
                        )
                        err = max(err, max(abs(ref[idx] - table)))
                    if n <= 16 and t < 2:
                        full = max(
                            full,
                            max(
                                abs(
                                    expand(n, offset, basis, ts)
                                    - physical(n, g, rows, p)
                                )
                            ),
                        )
                assert max(err, full) < 1e-11
                out.writerow(
                    [
                        n,
                        trial,
                        bridge,
                        1,
                        max(map(len, basis)),
                        sum(2 ** len(b) - 1 for b in basis),
                        err,
                        full if n <= 16 else "",
                    ]
                )


def bench(exe, old):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width free phase engine trial planned build_ns prep_ns sample_ns digest rss factors largest moments direct_groups lookup".split()
    )
    for n, h, phase in [
        (12, 0, 1),
        (16, 0, 1),
        (32, 16, 1),
        (64, 0, 1),
        (64, 32, 1),
        (128, 0, 1),
        (128, 64, 1),
        (128, 124, 1),
        (128, 0, 0),
        (128, 64, 0),
    ]:
        g, seq, _ = fixture(n, h, phase)
        p = np.random.default_rng(37205 + n + h).uniform(-1, 1, len(seq))
        rows = [[j] for j in range(n)]
        versions = [("old", old), ("new", exe)]
        for name, e in versions.copy():
            if run(e, n, g, rows, p[None], uniform=True) is None:
                versions.remove((name, e))
                out.writerow([n, h, phase, name, 0, 0] + [""] * 10)
        digests = {}
        for trial in range(7):
            for name, e in versions:
                v, rss, lines = sample(
                    e, n, g, rows, p, 0.01, 65536, "uniform_bench", 1 << 20
                )
                info = list(map(int, lines[0].split()))
                info[2] -= h
                assert digests.setdefault(name, v[-1]) == v[-1]
                out.writerow([n, h, phase, name, trial, 1, *v, rss, *info])
            versions.reverse()
        if not phase:
            assert digests["old"] == digests["new"]


if __name__ == "__main__":
    e = Path(sys.argv[1]).resolve()
    if sys.argv[2] == "check":
        check(e)
    else:
        bench(e, Path(sys.argv[3]).resolve())
