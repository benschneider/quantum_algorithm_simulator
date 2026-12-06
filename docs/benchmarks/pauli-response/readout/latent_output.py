"""Benchmark bounded output convolution and verify noisy tables."""

import csv
import json
from pathlib import Path
import sys
import numpy as np
from latent import addresses, pack
from latent_local import prepare
from latent_phase import hidden
from joint import physical
from joint_sampling import sample


def table(exe, n, g, rows, p, rate):
    _, _, lines = sample(exe, n, g, rows, p, rate, 0, "uniform_table", 0)
    offset, basis, t = map(json.loads, lines)
    idx = np.array(addresses([pack(x) for x in basis])) ^ pack(offset)
    assert len(set(idx)) == len(t)
    v = np.zeros(1 << len(rows))
    v[idx] = t
    return v


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("width outputs rate trial max_error tv shot_error band".split())
    for n in (16, 128):
        for k in (8, 10, 13):
            for trial in range(2):
                g, rows, pts, shift, blocks = prepare(n, k, 1, trial)
                idx = np.arange(1 << k)
                ideal = np.zeros(len(idx))
                ideal[shift] = 1.0
                for block in blocks:
                    ideal = sum(p[1] * ideal[idx ^ m] for m, p in block.items())
                for rate in (0.0, 0.01, 0.5, 0.97):
                    ref = ideal.copy()
                    for j in range(n):
                        m = sum((j in row) << i for i, row in enumerate(rows))
                        if m:
                            ref = (1 - rate) * ref + rate * ref[idx ^ m]
                    t = table(exe, n, g, rows, pts[1], rate)
                    err = max(abs(ref - t))
                    tv = abs(ref - t).sum() / 2
                    if n == 16:
                        full = physical(n, g, rows, pts[1], rate)
                        err = max(err, max(abs(t - full)))
                        tv = max(tv, abs(t - full).sum() / 2)
                    assert max(err, tv) < 1e-11
                    count = 65536
                    _, _, lines = sample(
                        exe,
                        n,
                        g,
                        rows,
                        pts[1],
                        rate,
                        count,
                        "uniform_output_raw",
                        1 << 20,
                    )
                    freq = (
                        np.bincount(np.array(list(map(int, lines))), minlength=len(t))
                        / count
                    )
                    diff = abs(freq - ref)
                    frac = max(
                        diff / (np.sqrt(60 * ref * (1 - ref) / count) + 20 / count)
                    )
                    assert frac < 1
                    out.writerow([n, k, rate, trial, err, tv, max(diff), frac])


def bench(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "outputs rank shots strategy trial build_ns prep_ns sample_ns digest rss lookup".split()
    )
    g, seq, _ = hidden(128, 0, 0)
    p = np.random.default_rng(37402).uniform(-1, 1, len(seq))
    for k, r in [(8, 8), (10, 10), (13, 13), (15, 15), (16, 16), (127, 127), (128, 10)]:
        rows = [[j % r] for j in range(k)]
        for count in [64, 256, 1024, 4096, 16384, 65536] if k <= 15 else [65536]:
            digests = {}
            modes = ["uniform_bench", "uniform_output_bench"]
            for trial in range(7):
                for strategy in modes:
                    v, rss, lines = sample(
                        exe, 128, g, rows, p, 0.01, count, strategy, 1 << 20
                    )
                    assert digests.setdefault(strategy, v[-1]) == v[-1]
                    out.writerow(
                        [
                            k,
                            r,
                            count,
                            strategy,
                            trial,
                            *v,
                            rss,
                            int(lines[0].split()[-1]),
                        ]
                    )
                modes.reverse()
            if r >= 16:
                assert len(set(digests.values())) == 1


if __name__ == "__main__":
    {"bench": bench, "check": check}[sys.argv[2]](Path(sys.argv[1]).resolve())
