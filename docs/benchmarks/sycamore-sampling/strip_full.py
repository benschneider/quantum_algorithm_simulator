"""Score the full 20-cycle column MPS on the published slice, then pilot iid sampling.

Run with one BLAS worker. A separate lightweight process polls worker RSS.
"""
import argparse
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import psutil

LIMIT = 4 * 1024**3
CAP = 32
SEED = 20261209
BATCH = 1024
SHOTS = 1_000_000


def peak_rss():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss if sys.platform == 'darwin' else rss * 1024


def wire_tensor_bound(groups):
    """Bound the exact QR-expanded chain using both sides of each internal cut."""
    widths = list(map(len, groups))
    ranks = [1]
    start = 0
    for n in widths:
        left = min(CAP, 1 << start)
        right = min(CAP, 1 << (sum(widths) - start - n))
        ranks.extend(min(left << i, right << (n - i)) for i in range(1, n + 1))
        start += n
    # Two complex128 amplitudes (32 bytes) per pair of boundary indices.
    return 32 * sum(left * right for left, right in zip(ranks, ranks[1:]))


def slice_scores(chain, archive):
    import numpy as np
    from published_slice import ARCHIVE_SHA256, OPEN, REVISION, reference, subspace

    exact = reference(archive)
    state = subspace(chain)
    p, q = np.abs(exact)**2, np.abs(state)**2
    p_mass, q_mass = p.sum(), q.sum()
    p /= p_mass
    q /= q_mass
    overlap = np.vdot(exact, state) / np.sqrt(p_mass * q_mass)
    return {
        'reference_archive_sha256': ARCHIVE_SHA256, 'reference_git_revision': REVISION,
        'open_wires_zero_based_q0_first': OPEN, 'other_wires_fixed_to': 0,
        'configurations_checked': len(p), 'reference_mass': p_mass, 'approx_mass': q_mass,
        'reference_conditional_self_linear_xeb': len(p) * (p @ p) - 1,
        'conditional_expected_linear_xeb': len(p) * (p @ q) - 1,
        'conditional_probability_pearson_r': np.corrcoef(p, q)[0, 1],
        'conditional_squared_state_overlap': abs(overlap)**2,
        'conditional_overlap_real': overlap.real, 'conditional_overlap_imag': overlap.imag,
    }


def site_readout(tensor):
    """For each binary prefix, store the summed effect of its suffix outcomes."""
    import numpy as np
    matrices = np.ascontiguousarray(tensor.transpose(1, 0, 2))
    effects = matrices @ matrices.conj().transpose(0, 2, 1)
    levels = []
    while len(effects) > 1:
        levels.append(np.ascontiguousarray(effects[0::2]))
        effects = effects[0::2] + effects[1::2]
    # The suffix after every site is right-canonical and the first site has norm 1.
    np.testing.assert_allclose(effects[0], np.eye(len(effects[0])), atol=1e-11, rtol=0.)
    return matrices, levels[::-1]


def draw_sites(readouts, wire_groups, rng, count):
    import numpy as np
    n = sum(map(len, wire_groups))
    out = np.full((count, n + 1), ord('\n'), dtype=np.uint8)
    v = np.ones((count, 1), dtype=np.complex128)
    for (matrices, levels), wires in zip(readouts, wire_groups):
        # Each shot uses its own independent uniform variate to invert this
        # site's conditional CDF, comparing the left child's Born mass at each bit.
        target = rng.random(count)
        selected = np.zeros(count, dtype=np.intp)
        conjugate = v.conj()[:, :, None]
        for level, wire in zip(levels, wires):
            product = level[selected] @ conjugate
            left = np.einsum('bi,bi->b', v, product[:, :, 0]).real
            if not np.isfinite(left).all() or left.min() < -1e-12:
                raise ArithmeticError('invalid conditional Born weight')
            right = target >= left
            target -= np.where(right, left, 0.)
            selected = 2 * selected + right
            out[:, wire] = ord('0') + right.astype(np.uint8)
        v = (v[:, None, :] @ matrices[selected])[:, 0, :]
        norm = np.linalg.norm(v, axis=1, keepdims=True)
        if np.any(norm == 0) or not np.isfinite(norm).all():
            raise ArithmeticError('invalid selected prefix norm')
        v /= norm
    return out


def write_shots(readouts, wire_groups, rng, count, destination=None):
    """Publish a complete verified file without replacing a previous run."""
    directory = destination.parent if destination is not None else None
    start = time.monotonic()
    with tempfile.NamedTemporaryFile(dir=directory) as out:
        for offset in range(0, count, BATCH):
            block = draw_sites(readouts, wire_groups, rng, min(BATCH, count - offset))
            out.write(block.tobytes())
        expected_bytes = count * (sum(map(len, wire_groups)) + 1)
        if out.tell() != expected_bytes:
            raise ValueError('unexpected shot byte count')
        out.flush()
        written = time.monotonic()
        out.seek(0)
        digest = hashlib.file_digest(out, 'sha256').hexdigest()
        if destination is not None:
            os.link(out.name, destination)
    return {'status': 'completed', 'shots': count, 'shot_file_bytes': expected_bytes,
            'sampling_and_write_seconds': written - start, 'shots_sha256_q0_first_lf': digest}


def sampler_control():
    """Exercise every site's CDF using independent dense six-wire probabilities."""
    import numpy as np
    wires = [[4, 1], [3, 0, 5], [2]]
    rng = np.random.default_rng(751)
    tensors = []
    for left, width, right in [(1, 4, 3), (3, 8, 2), (2, 2, 1)]:
        shape = (width * right, left)
        matrix = rng.normal(size=shape) + 1j * rng.normal(size=shape)
        q, _ = np.linalg.qr(matrix)
        tensors.append(q.T.reshape(left, width, right))
    state = (tensors[0].reshape(4, 3) @ tensors[1].reshape(3, 16)).reshape(32, 2)
    p = abs(state @ tensors[2].reshape(2, 2))**2
    p = p.reshape(4, 8, 2)
    count = 8192
    rng = np.random.default_rng(8392)
    draws = draw_sites([site_readout(t) for t in tensors], wires, rng, count)
    observed = draws[:, :-1] - ord('0')
    assert np.all(draws[:, -1] == ord('\n'))
    rng = np.random.default_rng(8392)
    chosen = []
    for i, group in enumerate(wires):
        marginal = p.sum(axis=tuple(range(i + 1, p.ndim)))
        conditionals = marginal[tuple(chosen)] if chosen else np.broadcast_to(marginal, (count, len(marginal)))
        cdf = np.cumsum(conditionals, axis=1)
        cdf /= cdf[:, -1:]
        direct = (rng.random((count, 1)) >= cdf).sum(axis=1)
        label = observed[:, group] @ (1 << np.arange(len(group) - 1, -1, -1))
        np.testing.assert_array_equal(label, direct)
        chosen.append(direct)
    labels = observed @ (1 << np.arange(5, -1, -1))
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / 'shots.txt'
        # Include a short final batch and verify the byte order against the draws above.
        count_file = BATCH + 3
        readouts = [site_readout(t) for t in tensors]
        expected_rng = np.random.default_rng(315)
        expected = b''.join(draw_sites(readouts, wires, expected_rng, n).tobytes() for n in (BATCH, 3))
        report = write_shots(readouts, wires, np.random.default_rng(315), count_file, path)
        if path.read_bytes() != expected or report['shots_sha256_q0_first_lf'] != hashlib.sha256(expected).hexdigest():
            raise AssertionError('persisted shots or digest differ from direct draws')
        try:
            write_shots(readouts, wires, np.random.default_rng(1), 1, path)
        except FileExistsError:
            pass
        else:
            raise AssertionError('existing shot file was replaced')
        if path.read_bytes() != expected:
            raise AssertionError('existing shot file changed')
    return {'dense_control_wires': 6, 'matched_shots': count, 'distinct_strings': len(np.unique(labels))}


def sample(strip, wire_groups, seconds_budget, destination):
    import numpy as np
    prepared = time.monotonic()
    readouts = [site_readout(a) for a in strip.a]
    start = time.monotonic()
    pilot = draw_sites(readouts, wire_groups, np.random.default_rng(0), BATCH)
    pilot_seconds = time.monotonic() - start
    estimate = pilot_seconds * SHOTS / len(pilot)
    report = {'readout_prepare_seconds': start - prepared, 'pilot_shots': len(pilot),
              'pilot_seconds': pilot_seconds, 'pilot_projected_million_seconds': estimate,
              'million_shot_budget_seconds': seconds_budget, 'requested_shots': SHOTS,
              'seed': SEED, 'rng': 'PCG64', 'batch': BATCH, 'shots': 0}
    print(f'Sampling pilot projects {estimate:.1f} s for one million.', file=sys.stderr, flush=True)
    if estimate > seconds_budget:
        report['status'] = 'skipped: pilot exceeds time budget'
        return report
    report.update(write_shots(readouts, wire_groups, np.random.default_rng(SEED), SHOTS, destination))
    if destination is not None:
        report['shots_out'] = str(destination)
    return report


def evolve_strip(args, groups, moments):
    from strip_mps import StripMPS

    start = time.monotonic()
    plan = None
    if args.adaptive_bonds:
        from strip_budget import pilot_plan
        plan = pilot_plan(groups, moments, args.evolution_cap)
    ranks = plan['ranks'] if plan else None
    strip = StripMPS(groups, max(ranks) if plan else args.evolution_cap, kernel=args.kernel,
                     bond_caps=ranks)

    def progress():
        for i, moment in enumerate(moments):
            if i and i % 16 == 0:
                print(f'Evolved {i} moments in {time.monotonic()-start:.1f} s.', file=sys.stderr, flush=True)
            yield moment

    strip.evolve(progress(), schedule=args.schedule)
    details = {}
    if plan:
        assert strip.storage_bytes <= plan['uniform_payload_budget']
        details['bond_allocation'] = plan
    return strip, details


def run(args, evolve=evolve_strip, score_fn=slice_scores):
    import cirq
    import numpy as np
    from depth_reference import DIGEST, load_circuit

    start = time.monotonic()
    wires, moments = load_circuit(args.source)
    groups = [sorted((q for q in wires if q.col == col), key=lambda q: q.row)
              for col in sorted({q.col for q in wires})]
    strip, details = evolve(args, groups, moments)
    groups = strip.groups
    wire_groups = [[wires.index(q) for q in g] for g in groups]
    evolved = time.monotonic()
    pre_round_bytes = strip.storage_bytes
    strip.round_bonds(CAP)
    assert max(a.shape[-1] for a in strip.a) <= CAP
    rounded = time.monotonic()
    bound = wire_tensor_bound(groups)
    # Leave 12 times the entire expanded chain for QR/SVD temporaries, fixed
    # slice joins, and the stripped 2^21-row outputs and comparison arrays.
    if psutil.Process().memory_info().rss + 12 * bound + 512 * 1024**2 >= LIMIT:
        raise MemoryError('exact chain expansion or published slice could exceed RSS budget')
    chain = strip.to_chain(wires)
    expanded = time.monotonic()
    chain_bytes = sum(x.nbytes for x in chain.a)
    assert chain_bytes <= bound
    score = score_fn(chain, args.archive)
    del chain
    scored = time.monotonic()
    report = {
        'source_sha256': DIGEST, 'qubits': len(wires), 'moments': len(moments),
        'one_wire_gates': sum(len(op.qubits) == 1 for m in moments for op in m),
        'two_wire_gates': sum(len(op.qubits) == 2 for m in moments for op in m),
        'kernel': args.kernel, 'groups_zero_based_q0_first': wire_groups, 'evolution_inter_strip_bond_cap': strip.cap,
        'readout_inter_strip_bond_cap': CAP, 'pre_round_strip_storage_bytes': pre_round_bytes,
        'cross_strip_splits': strip.splits, 'truncations_above_1e_14': strip.truncations,
        'max_single_split_discarded_weight': strip.max_discarded_weight,
        'final_strip_storage_bytes': strip.storage_bytes, 'exact_wire_chain_storage_bytes': chain_bytes,
        'exact_wire_chain_storage_bound_bytes': bound, 'source_load_and_evolve_seconds': evolved - start,
        'final_round_seconds': rounded - evolved, 'wire_chain_expansion_seconds': expanded - rounded,
        'slice_read_and_score_seconds': scored - expanded,
        'published_slice': score, 'full_distribution_xeb': None, 'worker_rss_limit_bytes': LIMIT,
        'peak_process_rss_through_slice_bytes': peak_rss(), 'python': platform.python_version(),
        'numpy': np.__version__, 'cirq': cirq.__version__, 'platform': platform.platform(),
        'thread_env': {k: os.environ.get(k) for k in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS')},
    }
    report["schedule"] = args.schedule
    report.update(details)
    print(f"Slice scored in {scored-start:.1f} s; conditional XEB "
          f"{score['conditional_expected_linear_xeb']:.8f}.", file=sys.stderr, flush=True)
    report['sampling'] = (sample(strip, wire_groups, args.sampling_budget_seconds, args.shots_out)
                          if args.sampling_budget_seconds > 0 else {'status': 'disabled', 'shots': 0})
    report['independent_sampler_control'] = sampler_control()
    report['peak_process_rss_bytes'] = peak_rss()
    if report['peak_process_rss_bytes'] > LIMIT:
        raise MemoryError('worker peak RSS exceeded budget')
    return report


def guarded_worker(command, env=None):
    start = time.monotonic()
    with tempfile.TemporaryFile(mode='w+') as output, subprocess.Popen(command, stdout=output, env=env) as worker:
        try:
            proc = psutil.Process(worker.pid)
            while worker.poll() is None:
                try:
                    if proc.memory_info().rss > LIMIT:
                        raise MemoryError('worker exceeded 4 GiB RSS')
                except psutil.NoSuchProcess:
                    break
                time.sleep(0.05)
            if worker.wait() != 0:
                raise RuntimeError('strip MPS worker failed')
            output.seek(0)
            report = json.load(output)
        finally:
            if worker.poll() is None:
                worker.kill()
                worker.wait()
    report['wall_seconds_including_worker_startup'] = time.monotonic() - start
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--kernel', choices=('expanded', 'reduced'), default='reduced')
    parser.add_argument('--evolution-cap', type=int, choices=(32, 64), default=32)
    parser.add_argument('--adaptive-bonds', action='store_true',
                        help='use a half-rank pilot and the uniform evolution cap as a storage budget')
    parser.add_argument('--shots-out', type=Path, help='save the full q0-first LF shot file to a new path')
    parser.add_argument('--sampling-budget-seconds', type=float, default=240.)
    parser.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument("--schedule", choices=("source", "by-cut", "paired", "cost-paired", "rank-paired"), default="source")
    args = parser.parse_args()
    if args.shots_out is not None:
        if args.sampling_budget_seconds <= 0:
            parser.error('--shots-out requires a positive sampling budget')
        if os.path.lexists(args.shots_out):
            parser.error('--shots-out already exists')
    if args.worker:
        print(json.dumps(run(args), indent=2, allow_nan=False))
        return
    report = guarded_worker([sys.executable, __file__, *sys.argv[1:], '--worker'])
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
