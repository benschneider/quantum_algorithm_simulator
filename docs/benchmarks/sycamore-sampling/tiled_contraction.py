"""Tile the larger operand when a tensordot would pack a large temporary matrix."""

import math

import numpy as np
from cotengra.contract import einsum, tensordot


def tiled_dot(left, right, axes, *, tile_bytes=4 << 20, min_bytes=32 << 20):
    la, ra = map(tuple, axes)
    if max(left.nbytes, right.nbytes) < min_bytes or not la:
        return tensordot(left, right, axes)
    swap = right.nbytes > left.nbytes
    a, b, ka, kb = (right, left, ra, la) if swap else (left, right, la, ra)
    fa = tuple(i for i in range(a.ndim) if i not in ka)
    fb = tuple(i for i in range(b.ndim) if i not in kb)
    ashape = tuple(a.shape[i] for i in fa)
    bshape = tuple(b.shape[i] for i in fb)
    k = math.prod(a.shape[i] for i in ka)
    m, n = math.prod(ashape), math.prod(bshape)
    if not fa or b.nbytes > min_bytes or m * max(k, n) * a.itemsize <= tile_bytes:
        return tensordot(left, right, axes)
    av = a.transpose(fa + ka)
    try:
        av.reshape((m, k), copy=False)
    except ValueError:
        pass
    else:
        return tensordot(left, right, axes)

    # Bound the input pack and the output tile. Keeping whole tensor axes
    # permits indexing a view before reshaping it into one matrix for BLAS.
    batch_rows = m
    prefix = 0
    while batch_rows * max(k, n) * a.itemsize > tile_bytes and prefix < len(fa):
        batch_rows //= ashape[prefix]
        prefix += 1
    bv = np.ascontiguousarray(b.transpose(kb + fb).reshape(k, n))
    dest = np.empty(ashape[:prefix] + (batch_rows, n), dtype=np.result_type(a, b))
    for index in np.ndindex(ashape[:prefix]):
        block = av[index].reshape(batch_rows, k)
        np.matmul(block, bv, out=dest[index])
    result = dest.reshape(ashape + bshape)
    if swap:
        order = tuple(range(len(fa), result.ndim)) + tuple(range(len(fa)))
        result = result.transpose(order)
    return result


def implementation(tile_bytes):
    def apply(a, b, axes):
        return tiled_dot(a, b, axes, tile_bytes=tile_bytes)

    return einsum, apply
