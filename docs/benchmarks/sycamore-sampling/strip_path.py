"""Apply a certified path operator to a column MPS before rounding its bonds."""
import time

import numpy as np
from scipy.linalg import eigh

from strip_mps import StripMPS
from strip_window_operator import compile_paths


def apply_site(tensor, offset, width, operator):
    left, _, right = tensor.shape
    bits = tensor.reshape(left, *(2,) * width, right)
    active_last = np.moveaxis(bits, offset + 1, -2).reshape(left, -1, 2, right)
    # Pair the old state bond with the operator bond identically on both sites.
    joined = np.tensordot(active_last, operator, axes=(2, 2)).transpose(0, 3, 1, 4, 2, 5)
    bits = joined.reshape(left * operator.shape[0], *(2,) * width, right * operator.shape[-1])
    return np.moveaxis(bits, -2, offset + 1).reshape(bits.shape[0], 1 << width, bits.shape[-1])


def compress_from_right(state, first, last, *, on_loss=None):
    state.move_center(last)
    for i in range(last, first, -1):
        tensor = state.a[i]
        left, d, right = tensor.shape
        cap = state.bond_caps[i - 1]
        if left <= cap or d * right <= cap:
            state.move_center(i - 1)
            continue
        matrix = tensor.reshape(left, d * right)
        # The Gram matrix is small in the strip geometry. QR of the projection
        # restores a right isometry even for exactly rank-deficient inputs.
        gram = matrix @ matrix.conj().T
        _, basis = eigh(gram, subset_by_index=(left - cap, left - 1), overwrite_a=True)
        projected = basis.conj().T @ matrix
        norm = np.linalg.norm(projected)
        total = float(np.linalg.norm(matrix)**2)
        lost = max(0., float(total - norm**2))
        if on_loss is not None:
            on_loss(lost / total)
        q, gauge = np.linalg.qr(projected.T)
        state.a[i] = q.T.reshape(cap, d, right)
        state.a[i - 1] = state.a[i - 1] @ (basis @ (gauge.T / norm))
        state.center = i - 1
        state.splits += 1
        state.truncations += int(lost > 1e-14)
        state.max_discarded_weight = max(state.max_discarded_weight, lost)


def apply_path(state, sequence, mpo):
    sites = [state.locations[q] for q in sequence]
    if sites[-1][0] < sites[0][0]:
        sites.reverse()
        mpo = [tensor.transpose(3, 1, 2, 0) for tensor in reversed(mpo)]
    first, last = sites[0][0], sites[-1][0]
    if [i for i, _ in sites] != list(range(first, last + 1)):
        raise ValueError("crossing path must visit consecutive sites once in order")
    state.move_center(first)
    for (i, offset), operator in zip(sites, mpo, strict=True):
        state.a[i] = apply_site(state.a[i], offset, len(state.groups[i]), operator)
    compress_from_right(state, first, last)


def evolve_paths(groups, moments, cap, *, grouped_gates=False):
    state = StripMPS(groups, cap)
    moments = list(moments)
    wires = list(state.locations)
    paths = gates = 0
    compile_seconds = 0.
    for start in range(0, len(moments), 8):
        window = moments[start:start + 8]
        tick = time.perf_counter()
        blocks = compile_paths(wires, window)
        compile_seconds += time.perf_counter() - tick
        for sequence, mpo in blocks:
            members = set(sequence)
            ops = [op for moment in window for op in moment if op.qubits[0] in members]
            gates += len(ops)
            if grouped_gates or len({state.locations[q][0] for q in sequence}) == 1:
                # Every gate inside a single site is exact; avoid a dense path unitary.
                state.evolve([ops])
            else:
                apply_path(state, sequence, mpo)
                paths += 1
    state.move_center(0)
    return state, dict(crossing_paths=paths, gates=gates, compile_seconds=compile_seconds)
