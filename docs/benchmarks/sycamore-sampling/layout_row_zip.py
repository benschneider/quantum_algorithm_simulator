"""Rotate a correlated strip MPS by absorbing its sites in a snake.

The incoming virtual bond remains open at the end of each row. Reversing the
new partial MPS puts that bond at the start of the next row. The two chains'
suffixes carry disjoint physical bits and are right-isometric, so projecting a
local matrix discards exactly the measured squared Frobenius norm at that cut.
"""

from copy import copy

import numpy as np

from strip_mps import StripMPS


class _TooLarge(Exception):
    pass


def _row_cores(tensor, group, chunks):
    order = [q for chunk in chunks for q in chunk]
    axes = [0, *(1 + group.index(q) for q in order), len(group) + 1]
    left, _, r = tensor.shape
    tail = tensor.reshape(left, *(2,) * len(group), r).transpose(axes)
    cores = []
    for chunk in reversed(chunks[1:]):
        width = 1 << len(chunk)
        q, gauge = np.linalg.qr(tail.reshape(-1, width * r).T)
        cores.append(q.T.reshape(-1, width, r))
        tail = gauge.T
        r = len(gauge)
    return [tail.reshape(left, 1 << len(chunks[0]), r), *reversed(cores)]


def _zip_site(carry, old, row, cap, budget, rng, final):
    # Matrix rows are (kept prefix, old site, new bits). Columns are
    # (old right bond, row right bond). Tile only the old site's physical axis.
    k, a, b = carry.shape
    _, p, c = old.shape
    _, q, d = row.shape
    m, n = k * p * q, c * d
    bytes_per_p = 16 * k * c * (2 * b + 3 * q * d)
    sketch = min(cap + 16, m, n)
    streamed = not final and min(m, n) > 2 * sketch and m * n > 262144
    if streamed:
        fixed = 16 * (6 * sketch * (m + n) + k * a * b)
        tile = min(p, (budget - fixed) // bytes_per_p)
    else:
        # The dense factorization needs a matrix copy, thin factors and LAPACK scratch.
        fixed = 16 * (6 * m * n + k * a * b)
        tile = p if fixed + bytes_per_p * p <= budget else 0
    if tile < 1:
        raise _TooLarge()
    left = carry.transpose(0, 2, 1).reshape(k * b, a)

    def block(i, j):
        mid = (left @ old[:, i:j, :].reshape(a, -1)).reshape(k, b, j - i, c)
        product = mid.transpose(0, 2, 3, 1) @ row.reshape(b, q * d)
        return (
            product.reshape(k, j - i, c, q, d).transpose(0, 1, 3, 2, 4).reshape(-1, n)
        )

    if streamed:
        # A seeded range sketch chooses the trial space. A second pass computes
        # the projected matrix exactly and calibrates the discarded weight.
        omega = rng.standard_normal((n, sketch)) + 1j * rng.standard_normal((n, sketch))
        y = np.empty((k, p, q, sketch), dtype=carry.dtype)
        total = 0.0
        for i in range(0, p, tile):
            j = min(p, i + tile)
            z = block(i, j)
            y[:, i:j] = (z @ omega).reshape(k, j - i, q, sketch)
            total += np.vdot(z, z).real
            del z
        basis = np.linalg.qr(y.reshape(m, sketch))[0].reshape(k, p, q, sketch)
        del y, omega
        projected = np.zeros((sketch, n), dtype=carry.dtype)
        for i in range(0, p, tile):
            j = min(i + tile, p)
            projected += basis[:, i:j].reshape(-1, sketch).conj().T @ block(i, j)
        u, s, vh = np.linalg.svd(projected, full_matrices=False)
        site = basis.reshape(m, sketch) @ u[:, :cap]
        transfer = s[:cap, None] * vh[:cap]
        lost = max(0.0, float(total - s[:cap] @ s[:cap]))
    else:
        matrix = block(0, p)
        if final:
            return matrix.reshape(k, p * q, n), None, 0.0, streamed
        if min(m, n) <= cap:
            site, transfer = np.linalg.qr(matrix)
            lost = 0.0
        else:
            u, s, vh = np.linalg.svd(matrix, full_matrices=False)
            site = u[:, :cap].copy()
            transfer = s[:cap, None] * vh[:cap]
            lost = float(s[cap:] @ s[cap:])
    return site.reshape(k, p * q, -1), transfer.reshape(-1, c, d), lost, streamed


def convert(state, target, cap, *, workspace_bytes=512 << 20):
    """Return (normalized row-zip MPS, diagnostics), or None on workspace refusal."""
    target = [tuple(g) for g in target]
    all_wires = [q for g in target for q in g]
    if (
        cap < 1
        or not target
        or not all(target)
        or len(set(all_wires)) != len(all_wires)
        or set(all_wires) != set(state.locations)
    ):
        raise ValueError("expected a positive cap and a partition of all input wires")
    if max(t.nbytes for t in state.a) * 10 > workspace_bytes:
        return None
    if 16 * sum(1 << len(g) for g in target) > workspace_bytes:
        return None
    source = copy(state)
    source.a = list(state.a)
    source.move_center(0)
    width = len(target)
    sites = [np.ones((1, 1, 1), dtype=np.complex128) for _ in target]
    labels = [[] for _ in target]
    rows = []
    rng = np.random.default_rng(18422)
    for i, (tensor, wires) in enumerate(zip(source.a, source.groups, strict=True)):
        backwards = i % 2 == 1
        chunks = [tuple(q for q in g if q in wires) for g in target]
        for label, chunk in zip(labels, chunks, strict=True):
            label.extend(chunk)
        if backwards:
            chunks.reverse()
        if i:
            sites = [a.transpose(2, 1, 0) for a in reversed(sites)]
        cores = _row_cores(tensor, wires, chunks)
        incoming = tensor.shape[0]
        carry = np.eye(incoming, dtype=tensor.dtype).reshape(1, incoming, incoming)
        losses = []
        sketched = 0
        try:
            for j, row in enumerate(cores):
                sites[j], carry, lost, streamed = _zip_site(
                    carry, sites[j], row, cap, workspace_bytes, rng, j == width - 1
                )
                losses.append(lost)
                sketched += int(streamed)
        except _TooLarge:
            return None
        norm = float(np.linalg.norm(sites[-1]))
        if norm == 0 or not np.isfinite(norm):
            raise ArithmeticError("row projection has zero or nonfinite norm")
        sites[-1] /= norm
        rows.append(
            dict(
                norm_before_normalization=norm,
                discarded_squared_norm=sum(losses),
                cuts_with_loss=sum(x > 1e-14 for x in losses),
                sketched_cuts=sketched,
            )
        )
    if backwards:
        sites = [a.transpose(2, 1, 0) for a in reversed(sites)]
    out = StripMPS(target, cap)
    for j, (t, old, new) in enumerate(zip(sites, labels, target, strict=True)):
        if tuple(old) != new:
            axes = [0, *(1 + old.index(q) for q in new), len(old) + 1]
            t = (
                t.reshape(t.shape[0], *(2,) * len(old), t.shape[-1])
                .transpose(axes)
                .reshape(t.shape)
            )
        out.a[j] = t
    out.center = 0 if backwards else width - 1
    return out, dict(
        rows=rows,
        cuts_with_loss=sum(r["cuts_with_loss"] for r in rows),
        sketched_cuts=sum(r["sketched_cuts"] for r in rows),
        workspace_bytes=workspace_bytes,
    )
