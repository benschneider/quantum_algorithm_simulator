"""Joint two-score distributions from selected Pauli moments."""

import io
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def moments(exe, lines, masks, points, timing=None, grad=False):
    with tempfile.TemporaryDirectory() as d:
        g, m, p = [Path(d) / s for s in ("g", "m", "p")]
        g.write_text("\n".join(["18", "Z0", *lines]))
        m.write_text(
            "\n".join(" ".join(f"Z{w}" for w in range(18) if x >> w & 1) for x in masks)
            + "\n"
        )
        np.savetxt(p, points)
        env = os.environ.copy()
        env.pop("MOMENT_GRADIENT", None)
        if grad:
            env["MOMENT_GRADIENT"] = "1"
        result = subprocess.run(
            [exe, g, "40", "moments", m, p], env=env, capture_output=True, check=True
        )
        raw = result.stdout
        if timing is not None:
            timing.extend(map(int, result.stderr.split()[1::2]))
    return np.loadtxt(io.BytesIO(raw), ndmin=2)


def operators(plan):
    c = np.array(plan["coeff"])
    inds = np.argmax(abs(c), axis=0)
    assert np.array_equal(abs(c[inds]), np.eye(16))
    m = np.array(plan["masks"], dtype=np.uint32)[inds]
    s = c[inds].diagonal()
    return np.r_[m, m[:8] ^ m[8:]], np.r_[s, s[:8] * s[8:]]


def tables(x, plan, rate):
    masks, sign = operators(plan)
    return (
        (x * sign * (1 - 2 * rate) ** np.bitwise_count(masks))
        .reshape(*x.shape[:-1], 3, 8)
        .swapaxes(-1, -2)
    )


def probs(table):
    # (++), (+-), (-+), (--). Physical shared bits are retained
    # through the product moment on the XOR of the two masks.
    a, b, c = table.T if table.ndim == 2 else np.moveaxis(table, -1, 0)
    p = (
        np.stack([1 + a + b + c, 1 + a - b - c, 1 - a + b - c, 1 - a - b + c], -1)
        * 0.25
    )
    assert np.min(p) > -1e-11
    p = np.maximum(p, 0)
    return p / p.sum(-1, keepdims=True)
