"""Keep busy neighboring column pairs in one MPS site while their cuts are hidden."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

from strip_full import LIMIT, guarded_worker, peak_rss
from strip_window_full import single_thread_env


def choose_pairs(weights, previous, allowed):
    # Maximize hidden crossings, then keep existing pairs on ties. Empty new
    # pairs never pay for themselves. Fixed tie order favors the lower cut.
    best = [(0, 0, ())] * (len(weights) + 2)
    for i in reversed(range(len(weights))):
        skip = best[i + 1]
        best[i] = skip
        if i in allowed and (weights[i] or i in previous):
            hits, kept, cuts = best[i + 2]
            candidate = (hits + weights[i], kept + (i in previous), (i, *cuts))
            if candidate[:2] >= skip[:2]:
                best[i] = candidate
    return best[0][2]


def set_groups(state, groups):
    state.groups = list(groups)
    state.locations = {wire: (site, bit) for site, group in enumerate(groups) for bit, wire in enumerate(group)}
    state.bond_caps = (state.cap,) * (len(groups) - 1)


def regroup(state, groups, previous, target):
    import numpy as np

    # Restore any newly exposed boundary by projecting in mixed-canonical form.
    max_loss = 0.
    for cut in sorted(set(previous) - set(target)):
        i = state.locations[groups[cut][0]][0]
        state.move_center(i)
        a = state.a[i]
        left_rank, _, right_rank = a.shape
        d, e = 1 << len(groups[cut]), 1 << len(groups[cut + 1])
        u, s, vh = np.linalg.svd(a.reshape(left_rank*d, e*right_rank), full_matrices=False)
        k = min(state.cap, len(s))
        max_loss = max(max_loss, float(s[k:] @ s[k:]))
        state.a[i:i+1] = [u[:, :k].reshape(left_rank, d, k),
                          ((s[:k] / np.linalg.norm(s[:k]))[:, None] * vh[:k]).reshape(k, e, right_rank)]
        set_groups(state, [*state.groups[:i], groups[cut], groups[cut+1], *state.groups[i+1:]])
        state.center = i + 1

    for cut in sorted(set(target) - set(previous)):
        i = state.locations[groups[cut][0]][0]
        left, right = state.a[i:i+2]
        left_rank, d, bond = left.shape
        _, e, right_rank = right.shape
        joined = (left.reshape(left_rank*d, bond) @ right.reshape(bond, e*right_rank)).reshape(left_rank, d*e, right_rank)
        state.a[i:i+2] = [joined]
        set_groups(state, [*state.groups[:i], (*groups[cut], *groups[cut+1]), *state.groups[i+2:]])
        if state.center > i:
            state.center -= 1
    return max_loss


def evolve(groups, moments, cap, *, static=False, window=8, max_site_bytes=64 << 20, before_readout=None):
    from strip_mps import StripMPS

    if window <= 0:
        raise ValueError("window must be positive")
    groups = [tuple(g) for g in groups]
    state = StripMPS(groups, cap)
    loc = {wire: i for i, group in enumerate(groups) for wire in group}
    moments = list(moments)
    windows = [moments[i:i+window] for i in range(0, len(moments), window)]

    def counts(batch):
        weights = [0] * (len(groups) - 1)
        for moment in batch:
            for gate in moment:
                sites = sorted({loc[wire] for wire in gate.qubits})
                if len(sites) > 1:
                    if sites != [sites[0], sites[0]+1]:
                        raise ValueError("only neighboring strip interactions supported")
                    weights[sites[0]] += 1
        return weights

    allowed = set()
    for i in range(len(groups)-1):
        left = min(cap, 1 << sum(map(len, groups[:i])))
        right = min(cap, 1 << sum(map(len, groups[i+2:])))
        if 16 * left * right * (1 << (len(groups[i]) + len(groups[i+1]))) <= max_site_bytes:
            allowed.add(i)
    static_cuts = choose_pairs(counts(moments), (), allowed) if static else ()
    current = ()
    plan = []
    max_loss = seconds = 0.
    hidden = crossing = splits = 0
    largest_window_state_bytes = 0
    for batch in windows:
        weights = counts(batch)
        target = static_cuts if static else choose_pairs(weights, current, allowed)
        start = time.perf_counter()
        max_loss = max(max_loss, regroup(state, groups, current, target))
        seconds += time.perf_counter() - start
        splits += len(set(current) - set(target))
        crossing += sum(weights)
        hidden += sum(weights[i] for i in target)
        current = target
        plan.append(list(current))
        state.evolve(batch, schedule="by-cut")
        largest_window_state_bytes = max(largest_window_state_bytes, state.storage_bytes)
    if before_readout is not None:
        before_readout.extend(state.a)
    start = time.perf_counter()
    max_loss = max(max_loss, regroup(state, groups, current, ()))
    state.move_center(0)
    seconds += time.perf_counter() - start
    return state, dict(cuts_by_window=plan, hidden_crossings=hidden, original_crossings=crossing,
                       split_count=splits+len(current), max_single_regroup_loss=max_loss,
                       regroup_seconds=seconds, max_merged_site_bytes=max_site_bytes,
                       largest_window_state_bytes=largest_window_state_bytes)


def run(args):
    import cirq
    import numpy as np
    from depth_reference import DIGEST
    from strip_mps import StripMPS
    from strip_width import geometry, score
    from strip_window_exact import IDEAL_24_SHA256

    _, groups, order, _, moments = geometry(args.source, args.columns, "columns")
    t = time.perf_counter()
    before_readout = []
    if args.mode == "columns":
        model = StripMPS(groups, args.cap)
        model.evolve(moments, schedule="by-cut")
        diagnostics = {}
    else:
        model, diagnostics = evolve(groups, moments, args.cap, static=args.mode == "static", before_readout=before_readout)
    duration = time.perf_counter() - t
    peak = peak_rss()
    if args.columns == 6 and args.ideal24:
        with args.ideal24.open('rb') as f:
            if hashlib.file_digest(f, 'sha256').hexdigest() != IDEAL_24_SHA256:
                raise ValueError("wrong 24-wire reference")
        ref = np.load(args.ideal24, mmap_mode="r")
    else:
        ref = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            moments, qubit_order=order).final_state_vector
    np.testing.assert_allclose(np.linalg.norm(ref), 1., atol=2e-12, rtol=0.)
    result = score(ref, model.a)
    if before_readout:
        diagnostics['score_before_return_to_columns'] = score(ref, before_readout)
    if args.columns == 3 and result['max_abs_amplitude_error'] >= 2e-12:
        raise ValueError("12-wire control disagrees with Cirq")
    return dict(source_sha256=DIGEST, mode=args.mode, qubits=len(order), cap=args.cap,
                moments=len(moments), gates=sum(1 for _ in moments.all_operations()),
                peak_evolution_bytes=peak, seconds=duration, diagnostics=diagnostics, score=result,
                scored_outputs=len(ref), final_state_bytes=model.storage_bytes, peak_with_scoring_bytes=peak_rss())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('--ideal24', type=Path)
    p.add_argument('--cap', type=int, default=32)
    p.add_argument('--columns', type=int, default=3, choices=[3, 5, 6])
    p.add_argument('--mode', choices=['columns', 'moving', 'static'])
    args = p.parse_args()
    if args.mode:
        data = run(args)
        if data['peak_with_scoring_bytes'] > LIMIT:
            raise MemoryError("worker exceeded 4 GiB")
    else:
        cmd = [sys.executable, __file__, str(args.source), '--cap', str(args.cap)]
        if args.ideal24:
            cmd.extend(['--ideal24', str(args.ideal24)])
        data = dict(blas_threads=1, worker_limit_bytes=LIMIT, runs=[
            guarded_worker([*cmd, '--columns', str(n), '--mode', mode], single_thread_env())
            for n in (3, 5, 6) for mode in ('columns', 'moving', 'static')])
    print(json.dumps(data, indent=2, allow_nan=False))
