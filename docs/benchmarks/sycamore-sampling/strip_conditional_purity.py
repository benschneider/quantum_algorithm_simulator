"""Condition on one side of a cut and sum over all unmeasured wires exactly.

For a Born draw x on A, let v_x=<x|psi> be the unnormalized state on B,
p_x=||v_x||². Independent x,y give E[|<v_x|v_y>|²/(p_x p_y)] = Tr(rho_A²).
The conditional estimator is in [0,1].
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.optimize import brentq
from scipy.special import rel_entr

from depth_reference import DIGEST
from strip_full import LIMIT, draw_sites, guarded_worker, peak_rss, site_readout
from strip_swap_purity import incoming_state, exact_cut
from strip_window_full import single_thread_env


def slices_for_site(tensor, group, measured):
    selected = [j for j, w in enumerate(group) if w in measured]
    other = [j for j, w in enumerate(group) if w not in measured]
    left, _, right = tensor.shape
    axes = [*(i + 1 for i in selected), 0, *(i + 1 for i in other), len(group) + 1]
    blocks = tensor.reshape(left, *(2,) * len(group), right).transpose(axes)
    blocks = np.ascontiguousarray(
        blocks.reshape(1 << len(selected), left, 1 << len(other), right)
    )
    bras = np.ascontiguousarray(
        blocks.reshape(len(blocks), -1, right).conj().transpose(0, 2, 1)
    )
    return selected, blocks, bras


def upper_from_bounded_mean(mean, n, failure=0.05):
    """Invert the lower-tail Chernoff bound for an IID [0,1] mean."""
    if mean == 0:
        return -math.expm1(math.log(failure) / n)
    if mean >= 1:
        return 1.0

    def f(u):
        return n * (rel_entr(mean, u) + rel_entr(1 - mean, 1 - u)) + math.log(failure)

    high = np.nextafter(1.0, 0.0)
    return brentq(f, mean, high, xtol=1e-15) if f(high) > 0 else 1.0


def conditional_scores(state, measured, draws):
    """Return one real purity contribution for each pair of full binary draws."""
    if len(draws) % 2 or len(draws[0]) != len(state.locations):
        raise ValueError("expected paired u8 bit arrays in state wire order")
    wires = list(state.locations)
    environments = [
        np.ones((len(draws) // 2, 1, 1), dtype=np.complex128) for _ in range(3)
    ]
    for tensor, group in zip(state.a, state.groups, strict=True):
        selected, block, bra = slices_for_site(tensor, group, measured)
        label = np.zeros(len(draws), dtype=np.intp)
        for j in selected:
            label = 2 * label + draws[:, wires.index(group[j])]
        a, b = np.split(label, 2)
        _, left, degree, right = block.shape
        for i, (x, y) in enumerate(((a, a), (b, b), (a, b))):
            env = environments[i]
            # Batch equal bra/ket labels together, sharing their site tensors.
            env_out = np.empty((len(env), right, right), dtype=env.dtype)
            keys = x * len(block) + y
            perm = np.argsort(keys, kind="stable")
            for indices in np.split(perm, np.flatnonzero(np.diff(keys[perm])) + 1):
                u, v = x[indices[0]], y[indices[0]]
                ket = block[v].reshape(left, degree * right)
                # Bound each selected batch's allocation for the intermediate.
                count = max(1, (8 << 20) // (16 * left * degree * right))
                for off in range(0, len(indices), count):
                    ids = indices[off : off + count]
                    mid = (env[ids] @ ket).reshape(-1, left * degree, right)
                    env_out[ids] = bra[u] @ mid
            environments[i] = env_out
    px, py, z = (v[:, 0, 0] for v in environments)
    if (
        max(np.max(abs(px.imag)), np.max(abs(py.imag))) > 1e-12
        or np.any(px.real <= 0)
        or np.any(py.real <= 0)
    ):
        raise ArithmeticError("invalid norm of a Born-conditioned state")
    result = abs(z) ** 2 / (px.real * py.real)
    if not np.isfinite(result).all() or np.max(result) > 1 + 1e-10:
        raise ArithmeticError("conditional squared overlap outside [0,1]")
    return np.clip(result, 0.0, 1.0)


def evaluate(state, left, pairs, seed):
    wires = list(state.locations)
    measured = set(left) if 2 * len(left) >= len(wires) else set(wires) - set(left)
    state.move_center(0)
    rng = np.random.default_rng(seed)
    readouts = [site_readout(t) for t in state.a]
    groups = [[wires.index(q) for q in g] for g in state.groups]
    values = []
    for offset in range(0, pairs, 256):
        n = min(pairs - offset, 256)
        draws = draw_sites(readouts, groups, rng, 2 * n)[:, :-1] - ord("0")
        values.append(conditional_scores(state, measured, draws))
    samples = np.concatenate(values)
    mean = float(samples.mean())
    variance = float(samples.var(ddof=1))
    upper = upper_from_bounded_mean(mean, pairs)
    return dict(
        pairs=pairs,
        seed=seed,
        measured_wires=len(measured),
        measured_side="left" if measured == set(left) else "right",
        mean_purity=mean,
        sample_variance=variance,
        standard_error=math.sqrt(variance / pairs),
        one_sided_95_purity_upper=upper,
        one_sided_95_rank32_mass_upper=min(1.0, math.sqrt(32 * upper)),
    )


def worker(args):
    tick = perf_counter()
    state, target = incoming_state(args.source, args.worker)
    key = hashlib.sha256()
    for t in state.a:
        key.update(str(t.shape).encode())
        key.update(np.ascontiguousarray(t).view(np.uint8))
    cut = min(
        range(1, len(target)),
        key=lambda i: abs(2 * sum(map(len, target[:i])) - args.worker),
    )
    left = [w for g in target[:cut] for w in g]
    info = evaluate(state, left, args.pairs, args.seed)
    if args.worker <= 20:
        info.update(exact_cut(state, left))
        if (
            abs(info["exact_purity"] - info["mean_purity"])
            > 6 * info["standard_error"] + 1e-12
        ):
            raise ArithmeticError("conditional estimator disagrees with dense control")
    return dict(
        qubits=args.worker,
        cut_after_target_strips=cut,
        left_wires=len(left),
        incoming_tensor_sha256=key.hexdigest(),
        **info,
        seconds=perf_counter() - tick,
        peak_bytes=peak_rss(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--pairs", type=int, default=65536)
    p.add_argument("--seed", type=int, default=61352)
    p.add_argument("--worker", type=int, choices=(12, 20, 24, 53))
    args = p.parse_args()
    if args.pairs < 2:
        p.error("at least two pairs required")
    if args.worker:
        report = worker(args)
    else:
        base = [
            sys.executable,
            __file__,
            str(args.source),
            "--pairs",
            str(args.pairs),
            "--seed",
            str(args.seed),
            "--worker",
        ]
        rows = [
            guarded_worker([*base, str(width)], single_thread_env())
            for width in (12, 20, 24, 53)
        ]
        report = dict(
            source_sha256=DIGEST,
            rss_limit_bytes=LIMIT,
            runs=rows,
            scope="Pure incoming candidate; one preselected target strip cut per width. Separate one-sided Chernoff confidence bounds.",
        )
    print(json.dumps(report, indent=2, allow_nan=False))
