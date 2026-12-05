"""60-digit Ising energy and all derivatives from dense local state vectors."""

from decimal import Decimal, localcontext
from functools import lru_cache

import mpmath as mp

from precision_reference import sincos, window


@lru_cache(maxsize=4)
def _phases(n):
    return [
        sincos(Decimal.from_float(0.27 + 0.07 * q + 0.11 * layer))
        for layer in range(3)
        for q in range(n)
    ]


@lru_cache(maxsize=8192)
def _local(n, q, points):
    # Each commuting CZ layer can extend the support of X_q or Z_q Z_(q+1)
    # by at most one neighbor per side. Reverse all three layers on that window.
    start, end = max(0, q - 3), min(n, q + 5)
    rotations = [(Decimal(0), Decimal(1))] * (3 * n)
    for layer, wire, angle in points:
        rotations[layer * n + wire] = sincos(Decimal.from_float(angle) / 2)
    value, *gradient = window(n, start, end, [q], rotations, _phases(n))
    return value, tuple(
        (index, gradient[index])
        for layer in range(3)
        for index in range(layer * n + start, layer * n + end)
    )


def reference(n, points):
    """Evaluate the three-layer Ising worker; points are (layer, wire, angle)."""
    points = tuple(sorted(points))
    with localcontext() as decimal_context, mp.workdps(70):
        decimal_context.prec = 60
        energy = Decimal(0)
        gradient = [Decimal(0)] * (3 * n)
        for q in range(n):
            local = tuple(p for p in points if q - 3 <= p[1] <= q + 4)
            value, partials = _local(n, q, local)
            energy += value
            for slot, value in partials:
                gradient[slot] += value
        return [mp.mpf(str(x)) for x in (energy, *gradient)]


def check_eight_wire_cases(cases):
    """Cross-check the local windows against the full 256-amplitude register."""
    from precision_reference import ising

    with localcontext() as decimal_context, mp.workdps(70):
        decimal_context.prec = 60
        worst = mp.mpf(0)
        for points in cases:
            angles = [Decimal(0)] * 24
            for layer, wire, angle in points:
                angles[8 * layer + wire] = Decimal.from_float(angle)
            expected = ising(angles, 8, full=True)
            actual = reference(8, points)
            worst = max(
                worst,
                *(
                    abs(a - mp.mpf(str(b)))
                    for a, b in zip(actual, expected, strict=True)
                ),
            )
        assert worst < mp.mpf("1e-55"), worst
        return worst
