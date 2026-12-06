"""Symmetric full and thick-restarted Rayleigh–Ritz with one stored basis."""

from functools import partial
import numpy as np


def search(apply, y, budget, limit=None, policy="ends", tolerance=None):
    """Search a real symmetric operator. A residual estimate only triggers early return.

    The caller must verify the residual for the returned vector independently.
    """
    if budget < 1 or (limit is not None and limit < 4) or policy not in ("ends", "low"):
        raise ValueError("invalid search budget or restart policy")
    width = min(limit or budget, budget)
    q = np.empty((len(y), width), order="F")
    t = np.zeros((width, width))
    count = 0
    y = y / np.linalg.norm(y)
    for step in range(budget):
        q[:, count] = y
        h = apply(y)
        basis = q[:, : count + 1]
        c = basis.T @ h
        t[: count + 1, count] = c
        t[count, : count + 1] = c
        r = h - basis @ c
        r -= basis @ (basis.T @ r)
        norm = np.linalg.norm(r)
        count += 1
        if tolerance is not None:
            _, vec = np.linalg.eigh(t[:count, :count])
            if norm * abs(vec[-1, 0]) <= tolerance:
                return basis @ vec[:, 0]
        if norm < 1e-13 or step + 1 == budget:
            _, vec = np.linalg.eigh(t[:count, :count])
            return basis @ vec[:, 0]
        y = r / norm
        if count == width:
            vals, vec = np.linalg.eigh(t)
            keep = width // 2
            idx = np.arange(keep)
            if policy == "ends":
                idx[keep // 2 :] += width - keep
            # Rotate independent row blocks to avoid a second full basis.
            coeff = vec[:, idx].copy()
            for start in range(0, len(y), 1024):
                block = q[start : start + 1024]
                block[:, :keep] = block @ coeff
            t[:keep, :keep] = np.diag(vals[idx])
            count = keep


METHODS = {
    "single": search,
    **{
        f"{policy}{width}": partial(search, limit=width, policy=policy)
        for width in (8, 16)
        for policy in ("low", "ends")
    },
}
