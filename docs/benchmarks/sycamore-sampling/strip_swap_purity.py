"""Estimate a target-cut purity on the frozen incoming second-switch candidate.

Swapping the left subsystems of two replicas exchanges a=psi(x)psi(y) and
b=psi(x')psi(y'). The bounded estimator f is invariant under that permutation,
so its expectation under |a|² equals its expectation under (|a|²+|b|²)/2.
The latter reduces to the sum of Re(a* b), the swap expectation Tr(rho_L²).
For ordered squared Schmidt coefficients p_i, Cauchy-Schwarz gives
(sum_{i<=r} p_i)^2 <= r sum_i p_i². Hence a confidence upper bound for
purity also bounds the attainable squared overlap of any rank-r state.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from depth_reference import DIGEST, load_circuit
from hardware_label_readout import amplitudes
from strip_factor_refined_route import convert as first_conversion
from strip_full import CAP, LIMIT, draw_sites, guarded_worker, peak_rss, site_readout
from strip_moving import evolve_moving
from strip_width import geometry, half_matrices
from strip_window_full import single_thread_env


def balanced_swap(a, b):
    """Bounded real swap estimator. Swapping the two subsystems exchanges a and b."""
    denominator = abs(a) ** 2 + abs(b) ** 2
    return np.divide(
        2 * (a.conj() * b).real,
        denominator,
        out=np.zeros_like(denominator),
        where=denominator != 0,
    )


def incoming_state(source, width):
    if width == 53:
        wires, moments = load_circuit(source)
        groups = [
            sorted((w for w in wires if w.col == c), key=lambda w: w.row)
            for c in sorted({w.col for w in wires})
        ]
    else:
        _, groups, _, _, moments = geometry(source, width // 4, "columns")

    class Found(Exception):
        pass

    changes = 0

    def switch(state, target, rank):
        nonlocal changes
        changes += 1
        if changes == 2:
            raise Found(state, target)
        return first_conversion(state, target, rank)

    try:
        evolve_moving(
            groups,
            moments,
            64 if width == 12 else CAP,
            regroup_fn=switch,
            return_to_columns=False,
        )
    except Found as found:
        return found.args
    raise ValueError("missing second switch")


def evaluate(state, left, pairs, seed):
    if pairs < 2:
        raise ValueError("need independent replicate pairs to estimate variance")
    wires = list(state.locations)
    if (
        len(wires) > 63
        or not left
        or set(left) >= set(wires)
        or not set(left) <= set(wires)
    ):
        raise ValueError("expected a nontrivial cut of at most 63 logical wires")
    mask = np.uint64(sum(1 << (len(wires) - 1 - wires.index(w)) for w in left))
    weights = 1 << np.arange(len(wires) - 1, -1, -1, dtype=np.uint64)
    state.move_center(0)
    readouts = [site_readout(a) for a in state.a]
    ids = [[wires.index(w) for w in g] for g in state.groups]
    rng = np.random.default_rng(seed)
    moments = np.zeros(2)
    for offset in range(0, pairs, 512):
        batch = min(512, pairs - offset)
        data = draw_sites(readouts, ids, rng, 2 * batch)
        ids_all = (data[:, :-1] - ord("0")).astype(np.uint64) @ weights
        x, y = np.split(ids_all, 2)
        diff = (x ^ y) & mask
        v = amplitudes(
            state, wires, np.concatenate((x, y, x ^ diff, y ^ diff)), left_is_q0=True
        )
        ax, ay, bx, by = np.split(v, 4)
        f = balanced_swap(ax * ay, bx * by)
        if not np.isfinite(f).all() or np.max(abs(f)) > 1 + 1e-12:
            raise ArithmeticError("invalid swap sample")
        moments += [np.sum(f), f @ f]
    mean = moments[0] / pairs
    variance = max(0.0, (moments[1] - pairs * mean**2) / (pairs - 1))
    # Empirical Bernstein for [−1,1], Maurer and Pontil 2009 Thm 4, applied to -f.
    log = math.log(2 / 0.05)
    upper = min(
        1.0,
        max(
            0.0,
            mean + math.sqrt(2 * variance * log / pairs) + 14 * log / (3 * (pairs - 1)),
        ),
    )
    return dict(
        pairs=pairs,
        seed=seed,
        mean_purity=mean,
        standard_error=math.sqrt(variance / pairs),
        one_sided_95_purity_upper=upper,
        one_sided_95_rank32_mass_upper=min(1.0, math.sqrt(32 * upper)),
    )


def exact_cut(state, left):
    wires = list(state.locations)
    right = [w for w in wires if w not in left]
    psi = np.matmul(*half_matrices(state.a)).reshape((2,) * len(wires))
    matrix = psi.transpose([wires.index(w) for w in [*left, *right]]).reshape(
        1 << len(left), -1
    )
    gram = (
        matrix @ matrix.conj().T
        if matrix.shape[0] <= matrix.shape[1]
        else matrix.conj().T @ matrix
    )
    lam = np.linalg.eigvalsh(gram)
    return dict(exact_purity=float(lam @ lam), exact_top32_mass=float(lam[-32:].sum()))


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
    result = evaluate(state, left, args.pairs, args.seed)
    if args.worker <= 20:
        result.update(exact_cut(state, left))
        if (
            abs(result["mean_purity"] - result["exact_purity"])
            > 5 * result["standard_error"] + 1e-12
        ):
            raise ArithmeticError("estimate disagrees with dense cut")
    return dict(
        qubits=args.worker,
        left_wires=len(left),
        right_wires=args.worker - len(left),
        cut_after_target_strips=cut,
        left_grid_coords=[[w.row, w.col] for w in left],
        incoming_tensor_sha256=key.hexdigest(),
        **result,
        seconds=perf_counter() - tick,
        peak_bytes=peak_rss(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--pairs", type=int, default=131072)
    p.add_argument("--seed", type=int, default=77189)
    p.add_argument("--worker", type=int, choices=(12, 20, 24, 53))
    args = p.parse_args()
    if args.worker:
        report = worker(args)
    else:
        cmd = [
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
            guarded_worker([*cmd, str(n)], single_thread_env())
            for n in (12, 20, 24, 53)
        ]
        report = dict(
            source_sha256=DIGEST,
            rss_limit_bytes=LIMIT,
            runs=rows,
            scope="One preselected cut per width on the incoming approximate checkpoint; separate one-sided confidence bounds per cut.",
        )
    print(json.dumps(report, indent=2, allow_nan=False))
