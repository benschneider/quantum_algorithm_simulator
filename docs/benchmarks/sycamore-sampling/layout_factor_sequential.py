"""Sequentially project a product of small factors into a new strip basis."""

from math import prod

import numpy as np
from scipy.linalg import eigh

from layout_factor_project import factor_chain
from layout_schmidt import factored_vectors
from strip_mps import StripMPS


def expand_site(rest, pieces, width):
    # Introduce physical bits one factor at a time. Process shrinking factors
    # first so intermediate tensor sizes never exceed the two endpoint sizes.
    factors = len(pieces)
    labels = list(range(factors))
    center_label = factors + width
    axes = [center_label, *labels]

    def growth(j):
        _, core, _ = pieces[j]
        return core.shape[0] * core.shape[1] / core.shape[-1]

    for j in sorted(
        (j for j, (_, core, _) in enumerate(pieces) if core is not None), key=growth
    ):
        offsets, reversed_core, _ = pieces[j]
        axis = axes.index(j)
        # factor_chain was built in reverse site order; its left bond is the
        # outgoing right bond in this sweep. Each remaining suffix is isometric.
        rest = np.tensordot(rest, reversed_core, axes=(axis, 2))
        rest = rest.reshape(*rest.shape[:-1], *(2,) * len(offsets))
        axes.pop(axis)
        axes.extend([j, *(factors + offset for offset in offsets)])
    order = [center_label, *range(factors, factors + width), *labels]
    rest = rest.transpose([axes.index(i) for i in order])
    next_bonds = rest.shape[width + 1 :]
    return rest.reshape(-1, prod(next_bonds)), next_bonds


def split(matrix, cap):
    rows, cols = matrix.shape
    k = min(rows, cols, cap)
    if rows == k:
        return np.eye(k, dtype=matrix.dtype), matrix
    if cols == k:
        return np.linalg.qr(matrix)

    if rows <= cols:
        gram = matrix @ matrix.conj().T
        _, basis = eigh(gram, subset_by_index=(rows - k, rows - 1), overwrite_a=True)
        return basis, basis.conj().T @ matrix

    gram = matrix.conj().T @ matrix
    _, basis = eigh(gram, subset_by_index=(cols - k, cols - 1), overwrite_a=True)
    # QR keeps a valid left basis even when some retained weights are zero.
    q, scale = np.linalg.qr(matrix @ basis)
    return q, scale @ basis.conj().T


def sequential_factors(state, target, cap, *, max_factor_wires=12, max_bytes=3 << 30):
    """Construct a normalized TT-SVD approximation without expanding the full state."""
    if min(cap, max_factor_wires, max_bytes) < 1:
        raise ValueError("positive rank and workspace limits required")
    target = tuple(tuple(g) for g in target)
    wires = [q for g in target for q in g]
    if (
        not all(target)
        or len(wires) != len(state.locations)
        or set(wires) != state.locations.keys()
    ):
        raise ValueError("target must partition source wires")
    factors = factored_vectors(state, max_factor_wires)
    if factors is None:
        return None
    chains = [factor_chain(q, v, target[::-1])[0][::-1] for q, v in factors]
    rank = 1
    virtual = [1] * len(factors)
    largest_workspace = 0
    stored = 0
    for group, pieces in zip(target, zip(*chains, strict=True), strict=True):
        previous_elements = rank * prod(virtual)
        virtual = [
            old if core is None else core.shape[0]
            for old, (_, core, _) in zip(virtual, pieces, strict=True)
        ]
        rows, cols = rank * (1 << len(group)), prod(virtual)
        rank = min(rows, cols, cap)
        # Covers two full matrix copies, destination, conjugation/sort, Gram
        # eigensolver arrays and retained state. The worker also enforces RSS.
        gram = min(rows, cols) ** 2 if min(rows, cols) > rank else 0
        workspace = stored + 16 * (
            3 * max(rows * cols, previous_elements)
            + 4 * gram
            + 3 * (rows + cols) * rank
        )
        largest_workspace = max(largest_workspace, workspace)
        if workspace > max_bytes:
            return None
        stored += 16 * rows * rank

    result = StripMPS(target, cap)
    rest = np.ones((1,) * (1 + len(factors)), dtype=np.complex128)
    retained_norms = []
    for i, (g, pieces) in enumerate(
        zip(target, zip(*chains, strict=True), strict=True)
    ):
        left = rest.shape[0]
        matrix, bonds = expand_site(rest, pieces, len(g))
        if i + 1 == len(target):
            norm = float(np.linalg.norm(matrix))
            if not np.isfinite(norm) or norm == 0:
                raise ArithmeticError("zero or nonfinite retained norm")
            result.a[i] = (matrix / norm).reshape(left, 1 << len(g), 1)
            break
        q, rest = split(matrix, cap)
        del matrix
        result.a[i] = q.reshape(left, 1 << len(g), -1)
        rest = rest.reshape(rest.shape[0], *bonds)
        retained_norms.append(float(np.linalg.norm(rest) ** 2))
    result.center = len(target) - 1
    result.move_center(0)
    return result, dict(
        estimated_peak_array_bytes=largest_workspace,
        retained_norms_squared=retained_norms,
        squared_overlap_from_projection=norm**2,
        tensor_bytes=result.storage_bytes,
    )
