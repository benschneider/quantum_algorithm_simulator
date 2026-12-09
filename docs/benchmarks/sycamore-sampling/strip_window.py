"""Variationally compress a wider MPS after short windows of source gates."""
import time

import numpy as np

from strip_mps import StripMPS


def with_cap(state, cap):
    # StripMPS replaces tensors on updates and during center shifts.
    result = StripMPS(state.groups, cap)
    result.a = list(state.a)
    result.center = state.center
    return result


def advance_left(env, a, b):
    mixed = (env @ b.reshape(b.shape[0], -1)).reshape(-1, b.shape[2])
    return a.reshape(-1, a.shape[2]).conj().T @ mixed


def advance_right(env, a, b):
    mixed = (b.reshape(-1, b.shape[2]) @ env.T).reshape(b.shape[0], -1)
    return a.reshape(a.shape[0], -1).conj() @ mixed.T


def squared_overlap(state, target):
    env = np.ones((1, 1), dtype=np.complex128)
    for a, b in zip(state.a, target.a, strict=True):
        env = advance_left(env, a, b)
    return float(abs(env.item())**2)


def project_site(left, tensor, right):
    mixed = (left @ tensor.reshape(tensor.shape[0], -1)).reshape(-1, tensor.shape[2])
    center = (mixed @ right.T).reshape(left.shape[0], tensor.shape[1], right.shape[0])
    norm = np.linalg.norm(center)
    if not (np.isfinite(norm) and norm > 0):
        raise ArithmeticError("window target has a zero or nonfinite projection")
    return center / norm


def refine(state, target):
    """Optimize each canonical center against a fixed target, visiting both directions."""
    state.move_center(0)
    unit = np.ones((1, 1), dtype=np.complex128)
    n = len(state.a)
    right = [None] * (n + 1)
    right[n] = unit
    for i in range(n - 1, 0, -1):
        right[i] = advance_right(right[i + 1], state.a[i], target.a[i])
    left = [unit]
    for i in range(n - 1):
        state.a[i] = project_site(left[i], target.a[i], right[i + 1])
        state.move_center(i + 1)
        left.append(advance_left(left[i], state.a[i], target.a[i]))
    suffix = unit
    for i in range(n - 1, 0, -1):
        state.a[i] = project_site(left[i], target.a[i], suffix)
        state.move_center(i - 1)
        suffix = advance_right(suffix, state.a[i], target.a[i])
    state.a[0] = project_site(unit, target.a[0], suffix)


def window_ranges(groups, moments, window, count_crossings):
    if not count_crossings:
        for start in range(0, len(moments), window):
            yield start, min(start + window, len(moments))
        return
    site = {q: i for i, group in enumerate(groups) for q in group}
    start = crossings = 0
    for stop, moment in enumerate(moments, 1):
        if any(len({site[q] for q in op.qubits}) > 1 for op in moment):
            crossings += 1
        if crossings == window:
            yield start, stop
            start, crossings = stop, 0
    if start < len(moments):
        yield start, len(moments)


def evolve_windows(groups, moments, cap, work_cap, window, sweeps, *, count_crossings=False):
    if not 1 <= cap <= work_cap or window < 1 or sweeps < 0:
        raise ValueError("invalid window, sweep count or rank allowance")
    incoming = StripMPS(groups, cap)
    diagnostics = []
    for offset, stop in window_ranges(groups, moments, window, count_crossings):
        started = time.perf_counter()
        target = with_cap(incoming, work_cap)
        target.evolve(moments[offset:stop], schedule="by-cut")
        evolved = time.perf_counter()
        incoming = with_cap(target, cap)
        needs_rounding = any(t.shape[2] > cap for t in target.a)
        fits = [1.]
        if needs_rounding:
            incoming.round_bonds(cap)
            fits = [squared_overlap(incoming, target)]
            for _ in range(sweeps):
                refine(incoming, target)
                fits.append(squared_overlap(incoming, target))
                if not np.isfinite(fits[-1]) or fits[-1] + 2e-11 < fits[-2]:
                    raise ArithmeticError("canonical projection decreased window fidelity")
        diagnostics.append(dict(first_moment=offset + 1, last_moment=stop,
                                target_truncations=target.truncations, target_splits=target.splits,
                                target_max_discarded_weight=target.max_discarded_weight,
                                target_bytes=target.storage_bytes, retained_bytes=incoming.storage_bytes,
                                fit_squared_overlaps=fits, evolution_seconds=evolved - started,
                                compression_and_diagnostics_seconds=time.perf_counter() - evolved))
    incoming.splits = sum(d["target_splits"] for d in diagnostics)
    incoming.truncations = sum(d["target_truncations"] for d in diagnostics)
    incoming.max_discarded_weight = max((d["target_max_discarded_weight"] for d in diagnostics), default=0.)
    return incoming, diagnostics
