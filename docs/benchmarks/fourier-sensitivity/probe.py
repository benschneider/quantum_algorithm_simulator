"""Read a phase-estimation spectral amplitude and its derivative with respect to detuning in bins."""

import argparse
import csv
import math
import resource
import subprocess
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent


def sinc_and_derivative(x):
    # sinc here has radian argument. A derivative of x*cos(x)-sin(x) loses
    # both leading terms near coincidence.
    if abs(x) < 0.01:
        u = x * x
        return 1 + u * (-1 / 6 + u * (1 / 120 - u / 5040)), x * (
            -1 / 3 + u * (1 / 30 - u / 840)
        )
    return math.sin(x) / x, (x * math.cos(x) - math.sin(x)) / (x * x)


def kernel(n, bins, phi):
    integer = round(phi)
    f = phi - integer
    t = (bins + integer + n // 2) % n - n // 2
    # Only the small residual f enters the numerator. Keeping it separate
    # from the integer avoids losing small detunings at distant bins.
    z = (t + f) * (math.pi / n)
    sine = np.sin(z)
    close = t == 0
    den = n * np.where(close, 1.0, sine)
    a = math.sin(math.pi * f)
    b = math.pi * math.cos(math.pi * f)
    phase_rate = math.pi * (1 - 1 / n)
    phase = np.exp(1j * (math.pi * f - z))
    amp = phase * (a / den)
    tangent = phase * (
        (b + 1j * phase_rate * a) / den - math.pi * a * np.cos(z) / den**2
    )
    if np.any(close):
        u, v = sinc_and_derivative(math.pi * f)
        w, dw = sinc_and_derivative(math.pi * f / n)
        ratio = u / w
        e = np.exp(1j * phase_rate * f)
        amp[close] = e * ratio
        tangent[close] = e * (
            1j * phase_rate * ratio + math.pi * (v - ratio * dw / n) / w
        )
    return amp, tangent


def sparse_read(state, ys, phi):
    xs = np.flatnonzero(state)
    coefs = state[xs]
    ans = np.empty(len(ys), complex)
    deriv = np.empty_like(ans)
    # Bound pairwise temporaries while allowing full-output control fixtures.
    tile = max(1, (1 << 16) // len(xs))
    for i in range(0, len(ys), tile):
        section = slice(i, i + tile)
        a, d = kernel(len(state), ys[section, None] + xs, phi)
        ans[section] = a @ coefs
        deriv[section] = d @ coefs
    return ans, deriv


def fft_read(state, ys, phi):
    k = np.arange(len(state), dtype=float) * (2 * math.pi / len(state))
    middle = np.fft.ifft(state, norm="ortho") * np.exp(1j * phi * k)
    return (
        np.fft.ifft(middle, norm="ortho")[ys],
        np.fft.ifft(middle * (1j * k), norm="ortho")[ys],
    )


def reference(n, x, y, phi):
    # Explicit geometric series and its derivative in 75-decimal arithmetic.
    t = x + y + mp.mpf(phi)
    terms = [mp.expjpi(2 * k * t / n) / n for k in range(n)]
    return mp.fsum(terms), mp.fsum(2j * mp.pi * k * z / n for k, z in enumerate(terms))


def correctness(path):
    mp.mp.dps = 75
    n = 64
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            "fixture bin_offset y abs_amplitude abs_tangent probability probability_slope abs_err tangent_abs_err".split()
        )
        cases = [
            (name, phi, y, [0], [1.0])
            for name, phi, y in [
                ("peak", 0.0, 0),
                ("adjacent_grid_null", 0.0, 1),
                ("periodic_peak", -65.0, 1),
                ("near_peak", 1e-14, 0),
                ("near_null", 1e-14, 1),
                ("negative_detuning", -1e-9, 31),
                ("quarter_bin_peak", 0.25, 0),
                ("quarter_bin_wrapped", 0.25, 63),
                ("half_bin", 0.5, 4),
                ("negative_half_bin", -0.5, 4),
            ]
        ]
        p, q = (reference(n, x, 3, 0.25)[0] for x in (1, 7))
        norm = mp.sqrt(abs(p) ** 2 + abs(q) ** 2)
        cases.append(
            (
                "off_grid_interference_null",
                0.25,
                3,
                [1, 7],
                [complex(q / norm), -complex(p / norm)],
            )
        )
        for name, phi, y, xs, coefs in cases:
            refs = [reference(n, x, y, phi) for x in xs]
            a0, d0 = (
                mp.fsum(mp.mpc(c) * z[i] for c, z in zip(coefs, refs)) for i in (0, 1)
            )
            state = np.zeros(n, complex)
            state[xs] = coefs
            a, d = (z[0] for z in sparse_read(state, np.array([y]), phi))
            ea, ed = float(abs(a - a0)), float(abs(d - d0))
            assert ea < 2e-15 and ed < 5e-15
            if name == "off_grid_interference_null":
                assert abs(a) < 1e-15 and abs(d) > 0.001
            if name == "adjacent_grid_null":
                assert a == 0 and abs(d) > 0.9
            writer.writerow(
                [
                    name,
                    phi,
                    y,
                    abs(a),
                    abs(d),
                    abs(a) ** 2,
                    2 * (a.conjugate() * d).real,
                    ea,
                    ed,
                ]
            )


def workload(w, s, m):
    rng = np.random.default_rng(931 + w)
    n = 1 << w
    state = np.zeros(n, complex)
    xs = rng.choice(n, s, replace=False)
    state[xs] = rng.normal(size=s) + 1j * rng.normal(size=s)
    state /= np.linalg.norm(state)
    ys = rng.choice(n, m, replace=False)
    ys[: min(m, s)] = (-xs[: min(m, s)]) % n
    return state, ys


def performance(path):
    cases = [
        (12, 1, 32),
        (12, 4096, 256),
        (16, 64, 256),
        (16, 4, 65536),
        (20, 4, 16),
        (20, 64, 256),
        (20, 1024, 1024),
    ]
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            "wires support queries trial sparse_ms fft_ms max_abs_amp_error max_abs_tangent_error".split()
        )
        for w, s, m in cases:
            state, ys = workload(w, s, m)
            for trial in range(6):
                times, vals = {}, {}
                methods = [sparse_read, fft_read]
                for method in methods if trial % 2 == 0 else methods[::-1]:
                    start = time.perf_counter()
                    vals[method] = method(state, ys, 0.25)
                    times[method] = (time.perf_counter() - start) * 1000
                errors = [
                    max(abs(a - b)) for a, b in zip(vals[sparse_read], vals[fft_read])
                ]
                assert errors[0] < 3e-14 and errors[1] < 2e-13, errors
                if trial:
                    writer.writerow(
                        [w, s, m, trial, times[sparse_read], times[fft_read], *errors]
                    )
            out.flush()


def isolated_case(w, s, m, method):
    state, ys = workload(w, s, m)
    run, other = (
        (sparse_read, fft_read) if method == "sparse" else (fft_read, sparse_read)
    )
    start = time.perf_counter()
    result = run(state, ys, 0.25)
    ms = (time.perf_counter() - start) * 1e3
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    mib = peak / (2**20 if sys.platform == "darwin" else 1024)
    ref = other(state, ys, 0.25)
    errors = [float(np.max(np.abs(a - b))) for a, b in zip(result, ref)]
    assert errors[0] < 3e-14 and errors[1] < 2e-13
    print(ms, mib, *errors)


def isolated_cases(path):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "wires support queries trial method ms peak_mib amplitude_error tangent_error".split()
        )
        for case in [(12, 4096, 256), (16, 4, 65536), (20, 64, 256)]:
            for trial in range(3):
                for method in ("sparse", "fft")[:: (-1 if trial % 2 else 1)]:
                    cmd = [sys.executable, __file__, "--case", *map(str, case), method]
                    result = subprocess.check_output(cmd, text=True).split()
                    writer.writerow([*case, trial + 1, method, *result])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument(
        "--rss",
        action="store_true",
        help="Run matched fresh processes and capture peak RSS",
    )
    parser.add_argument("--case", nargs=4, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.case:
        isolated_case(*map(int, args.case[:3]), args.case[3])
        sys.exit(0)
    args.out.mkdir(exist_ok=True, parents=True)
    if args.rss:
        isolated_cases(args.out / "derivative-rss.csv")
    else:
        correctness(args.out / "nodes.csv")
        performance(args.out / "timings.csv")
