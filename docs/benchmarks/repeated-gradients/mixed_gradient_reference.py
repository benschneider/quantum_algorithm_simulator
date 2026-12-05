"""Independent 60-digit statevector reference for mixed local Pauli objectives."""

from collections import defaultdict
from decimal import Decimal, localcontext
from functools import lru_cache

import mpmath as mp
import numpy as np

from precision_reference import halves, phase, ry, sincos

D = Decimal
DIAGONAL = {"s", "phase", "cz"}


def _decimal(x):
    return x if isinstance(x, D) else D.from_float(float(x))


def _wires(gate):
    return gate[1:3] if gate[0] in {"cx", "cz"} else gate[1:2]


def _past(wires, gates):
    """Conservative dependency search, ignoring observable Pauli identities."""
    live = set(wires)
    selected = []
    i = len(gates)
    while i:
        end = i
        i -= 1
        if gates[i][0] in DIAGONAL:
            # The whole diagonal run commutes. Gates disjoint from the live
            # operator can be moved next to it, then cancelled with their adjoints.
            while i and gates[i - 1][0] in DIAGONAL:
                i -= 1
        extra = set()
        for j in reversed(range(i, end)):
            operands = _wires(gates[j])
            if not live.isdisjoint(operands):
                selected.append(j)
                extra.update(operands)
        live.update(extra)
    return tuple(sorted(live)), tuple(reversed(selected))


@lru_cache(maxsize=512)
def _mask(width, first, second):
    ids = np.arange(1 << width)
    return (ids & (1 << first) != 0) & (ids & (1 << second) != 0)


def _apply(state, op, undo=False):
    name, wire, arg = op
    if name == "ry":
        s, c = arg
        ry(state, wire, -s if undo else s, c)
    elif name == "h":
        lo, hi = halves(state, wire)
        lo[:], hi[:] = (lo + hi) * arg, (lo - hi) * arg
    elif name == "s":
        _, (re, im) = halves(state, wire)
        re[:], im[:] = (im.copy(), -re) if undo else (-im, re.copy())
    elif name == "phase":
        s, c = arg
        phase(state, wire, -s if undo else s, c)
    elif name == "cx":
        ids = np.arange(state.shape[1])
        low = ids[(ids & (1 << wire) != 0) & (ids & (1 << arg) == 0)]
        high = low | (1 << arg)
        state[:, low], state[:, high] = state[:, high], state[:, low]
    elif name == "cz":
        state[:, _mask(state.shape[1].bit_length() - 1, wire, arg)] *= -1
    else:
        raise ValueError(name)


def _dense(wires, indices, gates, slots, terms, rotations, phases, gradient):
    local = {q: i for i, q in enumerate(wires)}
    sqrt_half = D(1) / D(2).sqrt()
    ops = []
    psi = np.full((2, 1 << len(wires)), D(0))
    psi[0, 0] = D(1)
    for j in indices:
        g = gates[j]
        name, wire = g[:2]
        if name == "ry":
            arg = rotations[slots[j]]
        elif name == "phase":
            arg = phases[g[2]]
        elif name in {"cx", "cz"}:
            arg = local[g[2]]
        else:
            arg = sqrt_half if name == "h" else None
        op = name, local[wire], arg
        _apply(psi, op)
        ops.append((slots[j], op))

    dual = np.full_like(psi, D(0))
    ids = np.arange(psi.shape[1])
    for weight, factors in terms:
        flip = sign = ys = 0
        for q, pauli in factors:
            bit = 1 << local[q]
            if pauli in "XY":
                flip |= bit
            if pauli in "ZY":
                sign |= bit
            ys += pauli == "Y"
        re, im = psi
        if ys % 2:
            re, im = -im, re
        scale = -_decimal(weight) if ys >= 2 else _decimal(weight)
        coeff = np.where(
            np.array([(i & sign).bit_count() % 2 for i in range(len(ids))]),
            -scale,
            scale,
        )
        dual[0, ids ^ flip] += re * coeff
        dual[1, ids ^ flip] += im * coeff
    energy = (psi * dual).sum()
    if gradient is not None:
        for slot, op in reversed(ops):
            if slot is not None:
                a, b = halves(psi, op[1])
                c, d = halves(dual, op[1])
                gradient[slot] += (a * d - b * c).sum()
            _apply(psi, op, True)
            _apply(dual, op, True)
    return energy


def reference(n, gates, terms, params, constant=0, *, full=False, _energy_only=False):
    """Return the energy followed by gradients in authored Ry order.

    Each term is (real weight, ((wire, Pauli), ...)). Input floats are promoted
    before trigonometry; diagonal phase entries are exp(i * angle).
    """
    with localcontext() as ctx, mp.workdps(75):
        ctx.prec = 60
        rotations = [sincos(_decimal(p) / 2) for p in params]
        phases = {g[2]: sincos(_decimal(g[2])) for g in gates if g[0] == "phase"}
        slots = []
        count = 0
        for g in gates:
            slots.append(count if g[0] == "ry" else None)
            count += g[0] == "ry"
        assert count == len(params)
        gradient = None if _energy_only else [D(0)] * count
        energy = _decimal(constant)
        if full:
            groups = {(tuple(range(n)), tuple(range(len(gates)))): terms}
        else:
            groups = defaultdict(list)
            for weight, factors in terms:
                graph = _past([q for q, _ in factors], gates)
                groups[graph].append((weight, factors))
        for (wires, selected), group in groups.items():
            energy += _dense(
                wires, selected, gates, slots, group, rotations, phases, gradient
            )
        return [mp.mpf(str(x)) for x in (energy, *(gradient or []))]


def check_small(n, gates, terms, params, constant=0):
    """Cross-check all entries on the entire register and three shifted entries."""
    assert n <= 14
    with localcontext() as ctx, mp.workdps(75):
        ctx.prec = 66
        args = (n, gates, terms)
        actual = reference(*args, params, constant)
        full = reference(*args, params, constant, full=True)
        worst = max(abs(a - b) for a, b in zip(actual, full, strict=True))
        shift_error = mp.mpf(0)
        for i in sorted({0, len(params) // 2, len(params) - 1}) if params else []:
            p = list(map(_decimal, params))
            h = D(str(mp.pi)) / 2
            p[i] += h
            plus = reference(*args, p, constant, full=True, _energy_only=True)[0]
            p[i] -= 2 * h
            minus = reference(*args, p, constant, full=True, _energy_only=True)[0]
            shift_error = max(shift_error, abs((plus - minus) / 2 - full[1 + i]))
        assert max(worst, shift_error) < mp.mpf("1e-54"), (worst, shift_error)
        return worst, shift_error
