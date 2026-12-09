"""Convert rank-one-separated factors directly into a capped strip layout."""
import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from depth_reference import DIGEST, load_circuit
from layout_schmidt import factored_vectors, overlap_with_factors
from strip_full import LIMIT, guarded_worker, peak_rss
from strip_mps import StripMPS
from strip_width import geometry
from strip_window_full import single_thread_env


def factor_chain(wires, vector, target):
    ordered = [q for group in target for q in group if q in wires]
    axes = [wires.index(q) for q in ordered]
    rest = vector.reshape((2,) * len(wires)).transpose(axes).ravel() / np.linalg.norm(vector)
    remaining = len(wires)
    left = 1
    weights = np.ones(1)
    chain = []
    residual_sq = 0.
    for group in target:
        offsets = [i for i, q in enumerate(group) if q in wires]
        if not offsets:
            chain.append((offsets, None, weights))
            continue
        dim = 1 << len(offsets)
        remaining -= len(offsets)
        if remaining:
            m = rest.reshape(left*dim, -1)
            u, s, vh = np.linalg.svd(m, full_matrices=False)
            rank = max(1, int(np.count_nonzero(s > s[0]*max(m.shape)*np.finfo(float).eps)))
            residual_sq += float(s[rank:] @ s[rank:])
            core = u[:, :rank].reshape(left, dim, rank)
            rest = s[:rank, None] * vh[:rank]
            weights = s[:rank]**2
            left = rank
        else:
            core = rest.reshape(left, dim, 1)
            weights = np.ones(1)
        chain.append((offsets, core, weights))
    return chain, residual_sq


def top_tuples(spectra, cap):
    # Keep one extra for reporting unresolved cutoff ties. Lexicographic order
    # breaks exact product ties; a tied cutoff admits multiple optimal subspaces.
    terms = [(1., ())]
    for values in spectra:
        extended = [(mass*w, indices + (j,)) for mass, indices in terms
                    for j, w in enumerate(values[:cap+1])]
        terms = sorted(extended, key=lambda pair: (-pair[0], pair[1]))[:cap+1]
    near_tie = len(terms) > cap and np.isclose(terms[cap][0], terms[cap-1][0], rtol=1e-12, atol=0)
    retained = terms[:cap]
    return (np.asarray([indices for _, indices in retained], dtype=np.intp),
            float(sum(mass for mass, _ in retained)), bool(near_tie))


def project_factors(state, target, cap, *, max_factor_wires=12, max_site_bytes=256 << 20):
    """Return the normalized native target MPS and diagnostics, or None if ineligible."""
    if min(cap, max_factor_wires, max_site_bytes) < 1:
        raise ValueError("positive caps required")
    target = tuple(tuple(g) for g in target)
    wires = [q for group in target for q in group]
    if len(wires) != len(state.locations) or set(wires) != state.locations.keys() or not all(target):
        raise ValueError("target must partition source wires")
    factors = factored_vectors(state, max_factor_wires)
    if factors is None:
        return None
    chains = []
    residuals = []
    for group, v in factors:
        chain, residual_sq = factor_chain(group, v, target)
        chains.append(chain)
        residuals.append(residual_sq)
    # Each source factor was normalized and is in left Schmidt coordinates at
    # every cut. Restrict the product of those bases on both ends of each site.
    previous = np.zeros((1, len(factors)), dtype=np.intp)
    tuples = [previous]
    masses, ties = [], []
    for i, group in enumerate(target):
        after, mass, tied = top_tuples([chain[i][2] for chain in chains], cap)
        if 16 * len(previous) * (1 << len(group)) * len(after) > max_site_bytes:
            return None
        tuples.append(after)
        previous = after
        if i + 1 < len(target):
            masses.append(mass)
            ties.append(tied)
    result = StripMPS(target, cap)
    for i, group in enumerate(target):
        before, after = tuples[i:i+2]
        site = np.ones((len(before), len(after), *(2,)*len(group)), dtype=np.complex128)
        for f, chain in enumerate(chains):
            offsets, core, _ = chain[i]
            left, right = before[:, f, None], after[None, :, f]
            if core is None:
                coefficients = left == right
            else:
                coefficients = core[left, :, right]
            axes = [2 if j in offsets else 1 for j in range(len(group))]
            site *= coefficients.reshape(len(before), len(after), *axes)
        result.a[i] = site.reshape(len(before), len(after), -1).transpose(0, 2, 1)
    # The projections need not commute. Orthogonalize the whole suffix before
    # normalizing the retained state; the product of separate cut masses is not its norm.
    result.center = len(target) - 1
    result.move_center(0)
    norm = float(np.linalg.norm(result.a[0]))
    if not np.isfinite(norm) or norm == 0:
        return None
    result.a[0] /= norm
    return result, dict(retained_cut_masses=masses, cutoff_near_ties=ties,
                        unnormalized_norm_squared=norm**2, factor_svd_tail_norms=np.sqrt(residuals).tolist(),
                        ranks=[len(t) for t in tuples[1:-1]], state_tensor_bytes=result.storage_bytes)


def run(source, size, cap):
    if size == 53:
        wires, moments = load_circuit(source)
        groups = [sorted((q for q in wires if q.col == c), key=lambda q: q.row)
                  for c in sorted({q.col for q in wires})]
    else:
        _, groups, wires, _, moments = geometry(source, size//4, "columns")
    state = StripMPS(groups, cap)
    state.evolve(moments[:8], schedule="by-cut")
    rows = [sorted((q for q in wires if q.row == r), key=lambda q: q.col)
            for r in sorted({q.row for q in wires})]
    start = perf_counter()
    candidate, stats = project_factors(state, rows, cap)
    elapsed = perf_counter()-start
    peak = peak_rss()
    verification = overlap_with_factors(factored_vectors(state, 12), candidate)
    if verification["squared_overlap"] > min(stats["retained_cut_masses"])+1e-11:
        raise ArithmeticError("overlap exceeds a cut ceiling")
    if size < 53:
        import cirq
        from strip_width import score
        order = [q for group in rows for q in group]
        ref = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            cirq.Circuit(moments[:8]), qubit_order=order).final_state_vector
        check = score(ref, candidate.a)
        np.testing.assert_allclose(check["squared_overlap"], verification["squared_overlap"], atol=1e-12, rtol=0)
        verification["dense_cirq"] = check
    return dict(qubits=size, cap=cap, moments=8, conversion_seconds=elapsed,
                peak_conversion_bytes=peak, stats=stats, verification=verification, peak_bytes=peak_rss())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--worker", nargs=2, type=int, help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.worker:
        report = run(args.source, *args.worker)
    else:
        env = single_thread_env()
        rows = [guarded_worker([sys.executable, __file__, str(args.source), "--worker", str(n), str(cap)], env)
                for n in (12, 20, 24, 53) for cap in (32, 128)]
        report = dict(source_sha256=DIGEST, limit_bytes=LIMIT, runs=rows)
    print(json.dumps(report, indent=2, allow_nan=False))
