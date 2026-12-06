"""Independent Fourier projection and shifted gradients for product and pair trials."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from excitation_input import save, HERE, reference as original


def fourier(theta, k, correlated):
    n = theta.shape[1]
    z = np.exp((2j * np.pi / (n + 1)) * np.arange(n + 1))[None, :]
    c, s = np.cos(theta.T[:, :, None] / 2), np.sin(theta.T[:, :, None] / 2)
    # Evaluate <psi|H z^N|psi> on the roots of unity. Evaluate all
    # powers in each two-site block. No truncated convolution.
    prob = np.ones((len(theta), n + 1), dtype=complex)
    val = np.zeros_like(prob)
    middle = prev = prob
    last = first = None
    for i in range(0, n, 2):
        a = c[i] * c[i + 1]
        b = s[i] * c[i + 1]
        h = c[i] * s[i + 1]
        d = s[i] * s[i + 1]
        if correlated:
            b, d = d, b
        q = a * a + z * (b * b + h * h + z * d * d)
        local = (
            (1 + i % 7) / 8 * (b * b + z * d * d)
            + (1 + (i + 1) % 7) / 8 * (h * h + z * d * d)
            - (1 + i % 5) / 8 * b * h
        )
        val = q * val + z * local * prob
        left = a * b + z * h * d
        if i:
            val -= (1 + (i - 1) % 5) / 8 * z * last * left * prev
        else:
            first = left
        last = a * h + z * b * d
        prev, prob = prob, prob * q
        if 0 < i < n - 2:
            middle = middle * q
    val -= (1 + (n - 1) % 5) / 8 * z * last * first * middle
    return np.fft.fft(val, axis=1)[:, k].real / (n + 1)


def reference(n, k, pairs):
    if not pairs and k <= 3:
        ps, old = original(n, k)
    else:
        old = None
        rng = np.random.default_rng(823 + n + k)
        ps = rng.normal(0, 0.3, (32, n))
        for p in ps:
            bits = np.zeros(n, dtype=int)
            bits[rng.choice(n, k, replace=False)] = 1
            if pairs:
                bits[1::2] ^= bits[::2]
            p += bits * np.pi
        ps[0] = 0
        ps[1] = np.pi / 2
        ps[2] = 2 * np.arcsin(np.sqrt(k / n))
        ps[3] = np.pi
    shift = np.eye(n) * np.pi / 2
    offsets = np.vstack([np.zeros(n), shift, -shift])
    frames = (ps[:, None, :] + offsets).reshape(-1, n)
    y = np.concatenate(
        [fourier(frames[i : i + 128], k, pairs) for i in range(0, len(frames), 128)]
    ).reshape(len(ps), -1)
    result = np.column_stack((y[:, 0], (y[:, 1 : n + 1] - y[:, n + 1 :]) / 2))
    if old is not None:
        assert np.max(abs(result - old)) < 1e-12
    return ps, result


def small():
    n = 6
    ps = np.random.default_rng(145).uniform(-np.pi, np.pi, (17, n))
    xs = np.arange(1 << n)
    bits = (xs[:, None] >> np.arange(n)) % 2
    for pairs in (True, False):
        prior = bits.copy()
        if pairs:
            prior[:, 1::2] ^= prior[:, ::2]
        for k in range(n + 1):
            expect = fourier(ps, k, pairs)
            for theta, r in zip(ps, expect):
                v = np.prod(
                    np.where(prior, np.sin(theta / 2), np.cos(theta / 2)), axis=1
                ) * (bits.sum(1) == k)
                hv = np.zeros_like(v)
                for i in range(n):
                    j = (i + 1) % n
                    hv += (1 + i % 7) / 8 * bits[:, i] * v
                    hv -= (
                        (1 + i % 5)
                        / 16
                        * (bits[:, i] != bits[:, j])
                        * v[xs ^ (1 << i) ^ (1 << j)]
                    )
                assert abs(v @ hv - r) < 1e-13


def run(worker, path):
    small()
    times = []
    summary = []
    for n, k in [(16, 2), (32, 3), (64, 3), (64, 16), (64, 32), (64, 61)]:
        for state in ["product", "pairs"]:
            ps, ref = reference(n, k, state == "pairs")
            inp = path / "angles"
            ps.astype("<f8").tofile(inp)
            modes = ["count", "sparse"] if min(k, n - k) <= 3 else ["count"]
            results = {}
            for rep in range(5):
                for mode in modes[:: (-1) ** rep]:
                    r, x = json.loads(
                        subprocess.check_output(
                            [worker, str(n), str(k), mode, inp, state]
                        )
                    )
                    y = np.array([[a, *g] for a, g in x])
                    assert ref.shape == y.shape
                    assert np.array_equal(y, results.setdefault(mode, y))
                    err = abs(y - ref)
                    assert err.max() < 1e-10
                    times.append(
                        dict(
                            n=n,
                            k=k,
                            state=state,
                            layout=mode,
                            rep=rep,
                            domain=math.comb(n, k),
                            coefficients=r.get("coefficients", ""),
                            values=r.get("values", ""),
                            terms=r.get("terms", ""),
                            setup_ms=r["setup_ms"],
                            single_us=r["single_us"],
                            rss_MiB=r["rss_MiB"],
                            energies=len(y),
                            gradients=err[:, 1:].size,
                            max_energy_error=err[:, 0].max(),
                            max_gradient_error=err[:, 1:].max(),
                        )
                    )
            for mode in modes:
                rs = [
                    r
                    for r in times
                    if (r["n"], r["k"], r["state"], r["layout"]) == (n, k, state, mode)
                ]
                row = dict(rs[0])
                del row["rep"]
                for name in ("setup_ms", "single_us", "rss_MiB"):
                    row[name] = np.median([r[name] for r in rs])
                row["max_diff_sparse"] = (
                    np.max(abs(results["count"] - results["sparse"]))
                    if "sparse" in results
                    else ""
                )
                summary.append(row)
    save("excitation_count.csv", summary)
    save("excitation_count_times.csv", times)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        if len(sys.argv) > 1:
            worker = Path(sys.argv[1]).resolve()
        else:
            sys.path.insert(0, str(HERE.parents[1] / "mixed-boundary"))
            from run import build

            worker = build(
                path, HERE / "excitation_input.rs", extra_crates=("libc", "serde_json")
            )
        run(worker, path)
