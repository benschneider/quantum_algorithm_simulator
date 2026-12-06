"""Signed rotation calibration from two compressed, noisy readout histograms."""

import csv
from pathlib import Path
import sys

import numpy as np
from joint import physical
from latent import run, expand


def circuit(m, extra=None):
    units = [1 << i for i in range(m)]
    masks = units + [s for s in range(1, 1 << m) if s not in units]
    if extra is not None:
        masks += extra
    n = len(masks)
    # Per-wire unknown angle and one shared reference control, on the same axis.
    g = [s for i in range(n) for s in (f"R {i} 1 Y{i}", f"R {n} 1 Y{i}")]
    g.extend(f"C {i} {j}" for i in range(m, n) for j in range(m) if (masks[i] >> j) & 1)
    return masks, g, [[i] for i in range(m)]


def walsh(v):
    a = np.array(v, dtype=float, copy=True)
    h = 1
    while h < len(a):
        t = a.reshape(-1, 2 * h)
        u, w = t[:, :h].copy(), t[:, h:].copy()
        t[:, :h] = u + w
        t[:, h:] = u - w
        h *= 2
    return a


def changes(plus, minus):
    a = walsh(plus / sum(plus))
    b = walsh(minus / sum(minus))
    if np.any(a * b <= 0):
        return None
    # Function of probe t: sum_s [t.s odd] log(bias_plus_s/bias_minus_s).
    # Its Walsh coefficient at nonzero s is -1/2 of that log ratio.
    return -2 * walsh(np.log(abs(a)) - np.log(abs(b))) / len(a)


def recover(p, q, masks, phi):
    if len(set(masks)) != len(masks) or 0 in masks:
        raise ValueError("readout cannot separate these sources")
    z = changes(p, q)
    if z is None:
        return None
    return np.arctan(-np.tanh(z[masks] / 2) / np.tan(phi))


def uncertainty(p, q, masks, phi):
    # Delta method on two independent normalized histograms. Each
    # observation contributes to ALL parity moments, so keep their covariance.
    n = len(p)
    H = np.array([walsh(row) for row in np.eye(n)])
    t = np.tanh(changes(p, q)[masks] / 2)
    slope = -(1 - t**2) / (2 * np.tan(phi) * (1 + (t / np.tan(phi)) ** 2))
    variance = np.zeros(len(masks))
    for hist in [p, q]:
        J = (-2 / n) * slope[:, None] * ((H[masks] / walsh(hist)) @ H)
        variance += ((J - (J @ hist)[:, None]) ** 2) @ hist
    return np.mean(variance)


def errors(m, drift=0.0):
    p = np.zeros(1 << m)
    p[0] = 1.0
    for mask, rate in [(1 << i, 0.02) for i in range(m)] + [
        (3, 0.08 + drift),
        ((1 << m) - 1, 0.04),
    ]:
        p = (1 - rate) * p + rate * p[np.arange(len(p)) ^ mask]
    return p


def noisy(p, q):
    # Direct convolution, independent of Fourier inversion.
    r = sum(w * p[np.arange(len(p)) ^ i] for i, w in enumerate(q))
    return r / r.sum()


def distributions(exe, m, theta, probes):
    masks, g, rows = circuit(m)
    points = np.array([np.r_[theta, t] for t in probes])
    offset, basis, tables = run(exe, len(theta), g, rows, points)
    assert sorted(basis) == sorted([[v] for v in masks]) and offset == 0
    # Check correspondence of the discovered signatures with parameter slots.
    for point, ts in zip(points, tables, strict=True):
        by_mask = {s[0]: v[0] - v[1] for s, v in zip(basis, ts)}
        assert max(abs(np.cos(theta + point[-1]) - [by_mask[s] for s in masks])) < 1e-13
    pred = np.array([expand(m, offset, basis, t) for t in tables])
    ref = np.array([physical(len(theta), g, rows, a) for a in points])
    err = np.max(abs(ref - pred))
    assert err < 1e-12
    return masks, ref, err


def controls(exe):
    rng = np.random.default_rng(37625)
    masks, g, rows = circuit(3, [3, 0])
    x = rng.uniform(-0.42, 0.42, len(masks))
    other = x.copy()
    j = masks.index(3)
    other[-2], other[j] = x[j], x[-2]
    other[-1] = 0.74
    pairs = np.array([np.r_[y, t] for t in [0, 0.3, -0.3] for y in [x, other]])
    off, basis, tables = run(exe, len(x), g, rows, pairs)
    assert sorted(basis) == sorted([[s] for s in masks if s])
    for a, b in zip(pairs[::2], pairs[1::2]):
        assert (
            max(abs(physical(len(x), g, rows, a) - physical(len(x), g, rows, b)))
            < 1e-13
        )
    pp = [expand(3, off, basis, ts) for ts in tables]
    assert np.max(abs(np.array(pp[::2]) - pp[1::2])) < 1e-13
    coeff = changes(pp[2], pp[4])
    for s in set(masks) - {0}:
        v = x[np.array(masks) == s]
        assert abs(coeff[s] - sum(np.log(np.cos(v + 0.3) / np.cos(v - 0.3)))) < 1e-12
    assert changes(np.ones(8), np.ones(8)) is None
    # With no reference, sign flips of arbitrary angles stay invisible.
    a = np.r_[x, 0.0]
    b = a.copy()
    b[::2] *= -1
    assert max(abs(physical(len(x), g, rows, a) - physical(len(x), g, rows, b))) < 1e-13
    try:
        recover(pp[2], pp[4], masks, 0.3)
    except ValueError:
        pass
    else:
        raise AssertionError("ambiguous signatures accepted")


def sweep(exe):
    controls(exe)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "wires outputs trial probe channel shots_per_setting repeats valid wrong_signs rmse max_error population_rmse population_max other_max min_moment forward_error predicted_rmse".split()
    )
    probes = [0.1, 0.2, 0.35, 0.55, 0.8]
    for m in [2, 3, 4]:
        n = (1 << m) - 1
        for trial in range(10):
            a, b = np.random.SeedSequence([37626, m, trial]).spawn(2)
            rng = np.random.default_rng(a)
            sample = np.random.default_rng(b)
            theta = rng.uniform(0.10, 0.45, n) * rng.choice([-1, 1], n)
            masks, ref, fwd = distributions(
                exe, m, theta, [t for phi in probes for t in (phi, -phi)]
            )
            for i, phi in enumerate(probes):
                for channel in ["ideal", "common", "drift"]:
                    p, q = ref[2 * i : 2 * i + 2].copy()
                    if channel != "ideal":
                        p = noisy(p, errors(m, 0.02 if channel == "drift" else 0))
                        q = noisy(q, errors(m))
                    p /= p.sum()
                    q /= q.sum()
                    x = recover(p, q, masks, phi)
                    delta = x - theta
                    other = max(abs(delta[np.array(masks) != 3]))
                    assert other < 1e-10
                    if channel != "drift":
                        assert max(abs(delta)) < 1e-10
                    else:
                        assert abs(delta[masks.index(3)]) > 0.005
                    moment = min(min(walsh(p)), min(walsh(q)))
                    var = uncertainty(p, q, masks, phi)
                    for shots in [256, 4096, 65536]:
                        count = 32
                        vals = [
                            recover(v, w, masks, phi)
                            for v, w in zip(
                                sample.multinomial(shots, p, count),
                                sample.multinomial(shots, q, count),
                            )
                        ]
                        valid = np.array([v for v in vals if v is not None])
                        if len(valid):
                            wrong = np.count_nonzero(valid * theta <= 0)
                            rmse = np.mean((valid - theta) ** 2) ** 0.5
                            mx = np.max(abs(valid - theta))
                        else:
                            wrong = rmse = mx = ""
                        out.writerow(
                            [
                                n,
                                m,
                                trial,
                                phi,
                                channel,
                                shots,
                                count,
                                len(valid),
                                wrong,
                                rmse,
                                mx,
                                np.mean(delta**2) ** 0.5,
                                max(abs(delta)),
                                other,
                                moment,
                                fwd,
                                np.sqrt(var / shots + np.mean(delta**2)),
                            ]
                        )
            sys.stdout.flush()


if __name__ == "__main__":
    sweep(Path(sys.argv[1]).resolve())
