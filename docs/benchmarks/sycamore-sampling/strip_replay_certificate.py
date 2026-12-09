"""Conservative rank certificate for replaying a unitary prefix from a product input."""

import cirq
import numpy as np


def two_wire_rank_bound(matrix):
    # U = sum_ij |i><j| tensor B_ij. Each nonzero 2x2 block adds
    # at most one Schmidt term. Either endpoint can supply the blocks.
    blocks = matrix.reshape(2, 2, 2, 2).transpose(0, 2, 1, 3) != 0
    return min(np.any(blocks, axis=(0, 1)).sum(), np.any(blocks, axis=(2, 3)).sum())


def certified_bonds(groups, moments, cap):
    """Return per-cut rank bounds, or None if replay at this cap cannot be certified."""
    sizes = [len(g) for g in groups]
    sites = {q: i for i, g in enumerate(groups) for q in g}
    n = sum(sizes)
    if cap < 1 or not sizes or not all(sizes) or len(sites) != n:
        raise ValueError("invalid partition or bond cap")
    physical = [1 << min(left, n - left) for left in np.cumsum(sizes[:-1]).tolist()]
    bounds = [1] * len(physical)
    for moment in moments:
        for op in moment:
            if not 1 <= len(op.qubits) <= 2 or any(
                q not in sites or q.dimension != 2 for q in op.qubits
            ):
                return None
            matrix = cirq.unitary(op, default=None)
            if matrix is None:
                return None
            endpoints = sorted(sites[q] for q in op.qubits)
            if endpoints[0] == endpoints[-1]:
                continue
            k = endpoints[0]
            if endpoints[-1] != k + 1:
                return None  # The strip gate kernel accepts only neighboring sites.
            terms = two_wire_rank_bound(matrix)
            bounds[k] = min(physical[k], bounds[k] * int(terms))
            if bounds[k] > cap:
                return None
    return bounds
