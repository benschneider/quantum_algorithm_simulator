"""Check native parity recovery with an independent Fourier calculation and shots."""

import csv
import functools
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import numpy as np
from scipy.stats import binom
from latent import run, addresses
from latent_compare import dual, walsh
from latent_diagnosis import fixture


def completion(cols, n):
    basis = {}

    def add(x):
        while x:
            j = x.bit_length() - 1
            if j not in basis:
                basis[j] = x
                return True
            x ^= basis[j]
        return False

    assert all(add(x) for x in cols)
    return dual(cols + [1 << i for i in range(n) if add(1 << i)], n)


@functools.cache
def critical(n):
    # Reject when count exceeds k. Check discreteness on both sides.
    k = int(binom.isf(0.01, n, 0.5))
    assert binom.sf(k, n, 0.5) <= 0.01 < binom.sf(k - 1, n, 0.5)
    return k


def power(n, signal):
    return binom.sf(critical(n), n, (1 + signal) / 2)


def budget(signal):
    for i in range(31):
        n = 1 << i
        if power(n, signal) >= 0.9:
            return n
    return ""


def collect(exe, n, gates, points, w, short, rate, seed, batches):
    with tempfile.TemporaryDirectory() as d:
        g, p = [Path(d) / name for name in ("g", "p")]
        g.write_text("\n".join([str(n), "Z0", *gates]))
        np.savetxt(p, points)
        lines = subprocess.check_output(
            [
                exe,
                g,
                str(len(gates)),
                "recover",
                f"{w:x}",
                f"{short:x}",
                str(rate),
                str(batches),
                str(seed),
                p,
            ],
            text=True,
        ).splitlines()
    h, att, ns = lines[0].split()
    values = np.array([list(map(int, line.split())) for line in lines[1:]]).reshape(
        len(points), batches, 3
    )
    return int(h), float(att), int(ns), values


def check(exe, confirm=False):
    size = 16384 if confirm else 1024
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        f"trial checks rate bias strategy weight attenuation fourier_error build_ns budget power{size} batches rejected positive".split()
    )
    n = 128
    batches = 64
    for trial in range(12, 24) if confirm else range(12):
        rng = random.Random(36702 + n * 100 + trial)
        _, _, inv, encode = fixture(rng, n)
        j = rng.choice([i for i in range(n) if inv[i].bit_count() > 1])
        for h in (12,) if confirm else (0, 12):
            omit = rng.sample([i for i in range(n) if i != j], h)
            sites = [i for i in range(n) if i not in omit]
            gates, _ = encode([("Y", [i], 0.0) for i in sites])
            biases = [0.0, 0.04] if confirm else [0.0, 0.04, 0.6]
            pts = np.full((len(biases), len(sites)), np.pi / 2)
            pts[:, sites.index(j)] = np.arccos(biases)
            offset, basis, ts = run(exe, n, gates, [[i] for i in range(n)], pts)
            assert offset == 0 and all(len(b) == 1 for b in basis)
            axes = completion([b[0] for b in basis], n)
            idx = np.argmax([abs(a[0] - b[0]) for a, b in zip(ts[0], ts[-1])])
            w = axes[idx]
            orbit = [w ^ v for v in addresses(axes[len(sites) :])]
            assert inv[j] in orbit
            short = min(orbit, key=int.bit_count)
            for ri, rate in enumerate([0.01] if confirm else [0.0, 0.01, 0.02, 0.03]):
                weights = np.array([x.bit_count() for x in orbit])
                signals = (1 - 2 * rate) ** weights
                # Inverse Walsh of the parity orbit gives signed joint
                # syndrome masses, in a possibly different check basis.
                expect = np.abs(walsh(signals)).mean()
                seed = 36800 + 10000 * trial + 100 * h + 10 * ri
                count, att, ns, vals = collect(
                    exe, n, gates, pts, w, short, rate, seed, batches * (size // 1024)
                )
                vals = vals.reshape(len(pts), batches, size // 1024, 3).sum(axis=2)
                err = abs(att - expect)
                assert count == h and err < 1e-12 and att >= signals.max() - 1e-12
                for vi, bias in enumerate(biases):
                    for k, (name, a) in enumerate(
                        zip(
                            ["original", "shortest", "corrected"],
                            [signals[0], signals.max(), att],
                        )
                    ):
                        x = vals[vi, :, k]
                        signal = bias * a
                        rejected = int((x > critical(size)).sum())
                        total = int(x.sum())
                        pow = power(size, signal)
                        for successes, num, prob in [
                            (rejected, batches, pow),
                            (total, batches * size, (1 + signal) / 2),
                        ]:
                            assert (
                                min(
                                    binom.cdf(successes, num, prob),
                                    binom.sf(successes - 1, num, prob),
                                )
                                > 1e-9
                            )
                        out.writerow(
                            [
                                trial,
                                h,
                                rate,
                                bias,
                                name,
                                [w.bit_count(), short.bit_count(), ""][k],
                                a,
                                err,
                                ns,
                                budget(signal) if bias else "",
                                pow,
                                batches,
                                rejected,
                                total,
                            ]
                        )


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(), sys.argv[2:] == ["confirm"])
