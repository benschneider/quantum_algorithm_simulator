"""Sweep a fixed-bond MPS against small independent incoming factors."""
import math

import numpy as np
import opt_einsum as oe

from layout_factor_project import factor_chain
from layout_schmidt import factored_vectors
from strip_window import with_cap


class WorkspaceLimit(Exception):
    pass


def refine_factors(incoming, projected, *, max_bytes=1 << 30):
    """Return (refined candidate, diagnostics) or None for an unaffordable sweep.

    max_bytes bounds the modeled array workspace; process RSS includes the
    interpreter, numerical libraries and their internal buffers.
    """
    if max_bytes <= 0:
        raise ValueError("workspace budget must be positive")
    if incoming.locations.keys() != projected.locations.keys():
        raise ValueError("candidate and incoming state must cover the same wires")
    if 3 * projected.storage_bytes > max_bytes:
        return None
    factors = factored_vectors(incoming, 12)
    if factors is None:
        return None
    state = with_cap(projected, projected.cap)
    state.move_center(0)
    chains = [factor_chain(w, v, state.groups)[0] for w, v in factors]
    n = len(chains)
    count = len(state.a)
    unit = np.ones(1, dtype=np.complex128)
    lefts = [unit]
    rights = [None] * count + [unit]
    largest = 0
    # Allow copies of original and mutable state plus a canonicalization buffer.
    reserved = 3 * state.storage_bytes + sum(v.nbytes for _, v in factors)
    reserved += sum(c.nbytes for chain in chains for _, c, _ in chain if c is not None)

    def take(i, left=None, right=None):
        nonlocal largest
        # Every absent factor is an identity on its own virtual index.
        group = state.groups[i]
        dims = [2] * len(group)
        in_legs = []
        out_legs = []
        phys = list(range(2*n, 2*n+len(group)))
        left_bond, right_bond = 2*n + len(group), 2*n + len(group) + 1
        args = []
        for k, chain in enumerate(chains):
            bits, tensor, weights = chain[i]
            in_rank = 1 if i == 0 else len(chain[i-1][2])
            out_rank = len(weights)
            input_leg = [k] if in_rank > 1 else []
            output_leg = [k if tensor is None else n+k] if out_rank > 1 else []
            in_legs.extend(input_leg)
            out_legs.extend(output_leg)
            if tensor is not None:
                shape = ([in_rank] if input_leg else []) + [2]*len(bits) + ([out_rank] if output_leg else [])
                args.extend((tensor.reshape(shape), [*input_leg, *[phys[b] for b in bits], *output_leg]))
        if left is not None:
            args.extend((left, [*in_legs, left_bond]))
        if right is not None:
            args.extend((right, [*out_legs, right_bond]))
        site = state.a[i]
        if left is None or right is None:
            # Plan on the original view before allocating a conjugated copy.
            args.extend((site.reshape(site.shape[0], *dims, site.shape[-1]), [left_bond, *phys, right_bond]))
            out = [*in_legs, left_bond] if left is None else [*out_legs, right_bond]
        else:
            out = [left_bond, *phys, right_bond]
        path, estimates = oe.contract_path(*args, out, optimize="greedy")
        needed = 16 * int(estimates.largest_intermediate)
        largest = max(largest, needed)
        cached = sum(a.nbytes for a in lefts + rights if a is not None)
        # Two operands, their possible packed copies and a result may coexist.
        if reserved + cached + 5 * needed + site.nbytes > max_bytes:
            raise WorkspaceLimit
        if left is None or right is None:
            args[-2] = args[-2].conj()
        result = oe.contract(*args, out, optimize=path)
        return result.reshape(site.shape) if left is not None and right is not None else result

    def update(i, left, right):
        direction = take(i, left=left, right=right)
        norm = np.linalg.norm(direction)
        if not np.isfinite(norm) or norm <= 0:
            raise ArithmeticError("vanishing projection at variational center")
        state.a[i] = direction / norm
        return float(norm)**2

    try:
        for i in range(count-1, 0, -1):
            rights[i] = take(i, right=rights[i+1])
        first = take(0, left=unit, right=rights[1])
        before = float(abs(np.vdot(state.a[0], first))**2)
        del first
        for i in range(count-1):
            update(i, lefts[i], rights[i+1])
            state.move_center(i+1)
            lefts.append(take(i, left=lefts[i]))
            rights[i+1] = None
        for i in range(count-1, 0, -1):
            update(i, lefts[i], rights[i+1])
            state.move_center(i-1)
            rights[i] = take(i, right=rights[i+1])
            rights[i+1] = None
            lefts.pop()
        after = update(0, unit, rights[1])
    except WorkspaceLimit:
        return None
    if not math.isfinite(after) or after + 1e-11 < before:
        raise ArithmeticError("variational sweep decreased overlap")
    return state, dict(squared_overlap_before=before, squared_overlap_after=after,
                       largest_intermediate_bytes=largest, array_budget_bytes=max_bytes)
