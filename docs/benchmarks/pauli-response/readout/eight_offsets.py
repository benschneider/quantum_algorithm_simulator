"""Shared 18-wire echo fixture with eight unknown pulse offsets."""

import numpy as np


def ladder():
    m = 8
    r = m + 1
    prefix = [f"H {j}" for j in range(r)] + [f"C {j} {r + j}" for j in range(r)]
    order = [e for j in range(m - 1) for _ in range(2) for e in (j, j + 1)]
    pulses = [(j, 1 / order.count(j)) for j in order]
    prog = "\n".join(
        [
            str(2 * r),
            "Z0",
            *prefix,
            *[f"R {j} {scale} X{j} Z{j + 1}" for j, scale in pulses],
            *reversed(prefix),
        ]
    )
    return prog, pulses


def edge_state(pulses, p):
    # Orthonormal ordered products K0^x0 ... Km^xm of K=-iP on
    # the maximally mixed half's purification. Ki^2=-I, adjacent
    # generators anticommute. This reference needs no readout masks.
    m = len(p)
    x = np.arange(1 << m)
    v = np.zeros((m + 1, 1 << m))
    v[0, 0] = 1
    for j, scale in pulses:
        dest = x ^ (1 << j)
        sign = 1 - 2 * ((x >> j) & 1)
        if j:
            sign *= 1 - 2 * ((x >> (j - 1)) & 1)
        w = np.empty_like(v)
        w[:, dest] = sign * v
        a = scale * p[j] / 2
        co, si = np.cos(a), np.sin(a)
        t = co * v + si * w
        t[j + 1] += scale / 2 * (co * w[0] - si * v[0])
        v = t
    return v
