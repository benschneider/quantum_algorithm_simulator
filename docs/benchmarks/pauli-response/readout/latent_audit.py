"""Compare shared and reference-only recovery under faults and noise drift."""

import csv
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import numpy as np
from scipy.stats import binom
from joint import physical
from latent import addresses, pack
from latent_compare import bits, project, walsh
from latent_diagnosis import fixture
from latent_recovery import completion


def invoke(exe, n, gates, w, edit, actual, seed, point):
    with tempfile.TemporaryDirectory() as d:
        g, p = [Path(d) / name for name in ("g", "p")]
        g.write_text("\n".join([str(n), "Z0", *gates]))
        np.savetxt(p, point)
        lines = subprocess.check_output(
            [
                exe,
                g,
                str(len(point)),
                "audit",
                f"{w:x}",
                f"{edit:x}",
                "0.01",
                str(actual),
                str(seed),
                p,
            ],
            text=True,
        ).splitlines()
    ref, shared, probs, att, scan, *data = map(json.loads, lines)
    return (
        [pack(x) for x in ref],
        [pack(x) for x in shared],
        np.array(probs),
        att,
        np.array(scan),
        np.array(data),
    )


def fourier(checks, mask, rate):
    signs = [(1 - 2 * rate) ** (m ^ mask).bit_count() for m in addresses(checks)]
    return walsh(signs) / len(signs)


def line(i, col):
    return f"R {i} 1 " + " ".join(f"X{j}" for j in bits(col))


def reference(checks, w, edit, actual, prob, mu):
    # Independent orbit transform of signed syndrome masses.
    c = fourier(checks, w, 0.01)
    t = fourier(checks, w, actual)
    f = np.where(c < 0, -1, 1)
    s = project(edit, checks)
    sign = (-1) ** ((edit & w).bit_count() % 2)
    shift = np.arange(len(c)) ^ s
    return 0.6 * abs(c).sum(), mu * ((1 - prob) * t @ f + prob * sign * t @ f[shift])


def monitor(data, null, probs, scan, pool):
    # Only reference predictions. No access to the candidate common
    # correction (column 2), the edit, or its syndrome.
    vals = data.reshape(-1, pool, data.shape[1]).sum(axis=1)
    size = pool * 4096
    counts = vals[:, [0, 1, 3]]
    p = np.array([*null, probs[0]])
    two = 2 * np.minimum(binom.cdf(counts, size, p), binom.sf(counts - 1, size, p))
    one = binom.sf(vals[:, 4:] - 1, size, probs[scan]).min(axis=1) * len(scan)
    alerts = np.column_stack((two, one)) <= 0.01 / 4
    return alerts.any(axis=1).sum(), alerts[:, 2].sum()


def check(exe, confirm=False):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "width trial edit strategy checks ideal_gap predicted_gap observed_gap normalized_gap rejected scan_size scan_reject hit unique matching_wires max_error combined quiet combined16 quiet16".split()
    )
    for n, h, reps in [(12, 4, 4), (128, 12, 12)]:
        for trial in range(reps, 2 * reps) if confirm else range(reps):
            rng = random.Random(36900 + 100 * n + trial)
            _, cols, _, _ = fixture(rng, n)
            cols = cols[: n - h]
            axes = completion(cols, n)
            # select a target with both on- and off-target physical perturbations available
            eligible = [1 << j for j in range(n) if project(1 << j, axes[n - h :])]
            j = rng.choice(
                [
                    j
                    for j, w in enumerate(axes[: n - h])
                    if any(v & w for v in eligible) and any(not v & w for v in eligible)
                ]
            )
            w = axes[j]
            on = rng.choice([v for v in eligible if v & w])
            off = rng.choice([v for v in eligible if not v & w])
            gates = [line(i, x) for i, x in enumerate(cols)]
            pts = np.full(len(cols) + 1, np.pi / 2)
            pts[j] = np.arccos(0.6)
            for k, (name, edit, prob, mu, actual) in enumerate(
                [
                    ("null", 0, 0.0, 0.6, 0.01),
                    ("break_target", on, 0.04, 0.6, 0.01),
                    ("break_other", off, 0.04, 0.6, 0.01),
                    ("in_span", cols[j], 0.0, 0.552, 0.01),
                    ("drift", 0, 0.0, 0.6, 0.015),
                ]
            ):
                pts[-1] = (
                    np.arccos(mu) - np.arccos(0.6)
                    if name == "in_span"
                    else 2 * np.arcsin(np.sqrt(prob))
                )
                seed = 36901 + 10000 * n + 100 * trial + k
                ref, shared, probs, att, scan, data = invoke(
                    exe, n, gates, w, edit, actual, seed, pts
                )
                assert len(ref) == h and len(shared) == h - int(prob != 0)
                assert all(project(x, shared) == 0 for x in cols + [edit])
                syn = project(edit, ref)
                ideal = mu * (1 - 2 * prob * ((w & edit).bit_count() % 2))
                err = max(abs(probs - fourier(ref, 0, 0.01)))
                base = fourier(ref, 0, actual)
                expect = (1 - prob) * base + prob * base[np.arange(len(base)) ^ syn]
                if n == 12:
                    seq = gates + ([line(len(cols), edit)] if edit else [])
                    full = physical(n, seq, [list(bits(x)) for x in ref], pts, actual)
                    err = max(err, max(abs(full - expect)))
                    q = physical(n, seq, [list(bits(w))], pts)
                    err = max(err, abs((q[0] - q[1]) - ideal))
                # Unknown single-wire shift. Bonferroni over distinct nonzero
                # single-wire syndromes, independent of the candidate description.
                null_means = [
                    (1 + 0.6 * 0.98 ** w.bit_count()) / 2,
                    (1 + 0.6 * att[0]) / 2,
                ]
                combined = monitor(data, null_means, probs, scan, 1)
                combined16 = monitor(data, null_means, probs, scan, 4)
                counts = data[:, 4:]
                pvals = binom.sf(counts - 1, 4096, probs[scan])
                significant = pvals <= 0.01 / len(scan)
                detected = significant.any(axis=1)
                found = detected & (scan[np.argmin(pvals, axis=1)] == syn)
                matching = (
                    sum(project(1 << i, ref) == syn for i in range(n)) if syn else 0
                )
                totals = counts.sum(axis=0)
                assert (
                    min(
                        binom.cdf(totals, 64 * 4096, expect[scan]).min(),
                        binom.sf(totals - 1, 64 * 4096, expect[scan]).min(),
                    )
                    > 1e-10
                )
                for i, (strategy, checks) in enumerate(
                    zip(["raw", "ref", "shared"], [[], ref, shared])
                ):
                    m0, m1 = reference(checks, w, edit, actual, prob, mu)
                    if i:
                        err = max(err, abs(m0 - 0.6 * att[i - 1]))
                    if strategy == "shared" and actual == 0.01:
                        err = max(err, abs(m1 - ideal * att[1]))
                    assert err < 1e-11
                    x = data[:, i]
                    mean = (2 * x.mean() / 4096) - 1
                    p = (1 + m1) / 2
                    assert (
                        min(
                            binom.sf(x.sum() - 1, 64 * 4096, p),
                            binom.cdf(x.sum(), 64 * 4096, p),
                        )
                        > 1e-9
                    )
                    null = (1 + m0) / 2
                    reject = (binom.cdf(x, 4096, null) <= 0.005) | (
                        binom.sf(x - 1, 4096, null) <= 0.005
                    )
                    out.writerow(
                        [
                            n,
                            trial,
                            name,
                            strategy,
                            len(checks),
                            0.6 - ideal,
                            m0 - m1,
                            m0 - mean,
                            (m0 - m1) * 0.6 / m0,
                            reject.sum(),
                            len(scan),
                            detected.sum(),
                            found.sum(),
                            found.sum() if matching == 1 else 0,
                            matching,
                            err,
                            *combined,
                            *combined16,
                        ]
                    )


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(), sys.argv[2:] == ["confirm"])
