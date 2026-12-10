"""Contract a large operand as strided batches of BLAS-compatible matrices."""

import math
from functools import partial
from itertools import groupby

import numpy as np
from cotengra.contract import einsum, tensordot


def _matrix_view(a, contracted):
    """Return free-axis batches and an M×K matrix view for each batch."""
    if any(s <= 0 for s in a.strides):
        return None
    physical = sorted(range(a.ndim), key=lambda i: a.strides[i], reverse=True)
    kr = tuple(i for i in physical if i in contracted)
    free = tuple(i for i in physical if i not in contracted)
    k = math.prod(a.shape[i] for i in kr)
    # A run of adjacent physical free axes can form a single row index. Any
    # remaining free axes identify independent products with the same RHS.
    runs = [tuple(g) for is_free, g in groupby(physical, key=lambda i: i in free) if is_free]
    for row in sorted(runs, key=lambda g: math.prod(a.shape[i] for i in g), reverse=True):
        batch = tuple(i for i in free if i not in row)
        batch_shape = tuple(a.shape[i] for i in batch)
        m = math.prod(a.shape[i] for i in row)
        if m < 8 or math.prod(batch_shape) > 8192:
            continue
        try:
            view = a.transpose(batch + row + kr).reshape((*batch_shape, m, k), copy=False)
        except ValueError:
            continue
        sm, sk = view.strides[-2:]
        if (sk == a.itemsize and sm >= k * sk) or (sm == a.itemsize and sk >= m * sm):
            return view, batch + row, kr
    return None


def batched_dot(left, right, axes, *, min_bytes=16 << 20, max_rhs=8 << 20, stats=None):
    la, ra = map(tuple, axes)
    swap = right.nbytes > left.nbytes
    a, b, ka, kb = (right, left, ra, la) if swap else (left, right, la, ra)
    if a.nbytes < min_bytes or b.nbytes > max_rhs or not ka:
        return tensordot(left, right, axes)
    proposal = _matrix_view(a, ka)
    if proposal is None:
        return tensordot(left, right, axes)

    av, afree, ak = proposal
    # Reordering the summed coordinates must reorder both operands identically.
    bk = tuple(kb[ka.index(i)] for i in ak)
    bfree = tuple(i for i in range(b.ndim) if i not in kb)
    bv = np.ascontiguousarray(b.transpose(bk + bfree)).reshape(av.shape[-1], -1)
    value = np.matmul(av, bv)
    shape = tuple(a.shape[i] for i in afree) + tuple(b.shape[i] for i in bfree)
    acanonical = tuple(afree.index(i) for i in sorted(afree))
    bcanonical = tuple(range(len(afree), len(shape)))
    if stats is not None:
        stats["merges"] += 1
        stats["large_operand_bytes"] += a.nbytes
        stats["batched_matrices"] += math.prod(av.shape[:-2])
    return value.reshape(shape).transpose(bcanonical + acanonical if swap else acanonical + bcanonical)


def implementation(stats=None):
    return einsum, partial(batched_dot, stats=stats)
