"""Dense patch diagnostic for direct strip reorientation and compression.

python strip_moving_direct.py SOURCE.py --ideal-24 IDEAL.npy > strip_moving_direct.json
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

from strip_full import LIMIT, guarded_worker, peak_rss
from strip_window_full import single_thread_env


def flatten(groups):
    return [q for g in groups for q in g]


def reorder(vector, before, after):
    axes = [before.index(q) for q in after]
    return vector.reshape((2,) * len(before)).transpose(axes).ravel()


def project(model, target, cap):
    from strip_mps import StripMPS
    from strip_width import compress_reference, half_matrices, score
    from strip_window_exact import check_norm

    start = time.perf_counter()
    left, right = half_matrices(model.a)
    candidate = reorder((left @ right).ravel(), flatten(model.groups), flatten(target))
    out = StripMPS(target, cap)
    out.a = compress_reference(candidate, [1 << len(g) for g in target], cap)
    out.center = len(target) - 1
    elapsed = time.perf_counter() - start
    check_norm(candidate)
    overlap = score(candidate, out.a)['squared_overlap']
    return out, dict(fit_seconds=elapsed, verify_seconds=time.perf_counter() - start - elapsed,
                     squared_overlap_with_incoming=overlap,
                     projection_loss=max(0., 1. - overlap))


def run(source, ideal24, ncols, cap):
    import cirq
    import numpy as np
    from depth_reference import DIGEST
    from strip_moving import choose_groups
    from strip_mps import StripMPS
    from strip_width import geometry, score
    from strip_window_exact import check_norm, IDEAL_24_SHA256

    wires, columns, order, _, moments = geometry(source, ncols, 'columns')
    _, rows, _, _, _ = geometry(source, ncols, 'rows')
    columns = tuple(tuple(g) for g in columns)
    rows = tuple(tuple(g) for g in rows)
    current = columns
    start = time.perf_counter()
    model = StripMPS(current, cap)
    switches, layouts = [], []
    gates = crossings = 0
    for i in range(0, len(moments), 8):
        window = moments[i:i + 8]
        chosen = choose_groups((columns, rows), current, window)
        if chosen != current:
            model, stats = project(model, chosen, cap)
            switches.append(dict(after_moments=i, **stats))
            current = chosen
        layouts.append('columns' if current == columns else 'rows')
        for op in window.all_operations():
            gates += 1
            crossings += len({model.locations[q][0] for q in op.qubits}) > 1
        model.evolve(window, schedule='by-cut')
    final_native = model
    if current != columns:
        model, stats = project(model, columns, cap)
        switches.append(dict(after_moments=len(moments), **stats))
    duration = time.perf_counter() - start
    evolution_peak = peak_rss()
    reference_sha = None
    if ncols == 6 and ideal24:
        with ideal24.open('rb') as f:
            reference_sha = hashlib.file_digest(f, 'sha256').hexdigest()
        if reference_sha != IDEAL_24_SHA256:
            raise ValueError('24-wire independent reference digest mismatch')
        ideal = np.load(ideal24, mmap_mode='r')
    else:
        ideal = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            moments, qubit_order=order).final_state_vector
    check_norm(ideal)
    if current != columns:
        native = score(reorder(ideal, order, flatten(current)), final_native.a)
    final = score(ideal, model.a)
    if current == columns:
        native = final
    if ncols == 3 and max(s['max_abs_amplitude_error'] for s in (native, final)) >= 1e-12:
        raise ValueError('untruncated 12-wire control mismatch')
    if peak_rss() >= LIMIT:
        raise MemoryError('worker exceeded 4 GiB')
    return dict(source_sha256=DIGEST, reference_file_sha256=reference_sha,
                cap=cap, qubits=len(order), original_wire_order=[wires.index(q) for q in order],
                gates=gates, crossings=crossings, moments=len(moments), outputs_checked=ideal.size,
                layouts=layouts, conversions=switches, native_layout=layouts[-1],
                evolution_and_conversion_seconds=duration - sum(x['verify_seconds'] for x in switches),
                seconds_including_fit_diagnostics=duration, peak_evolution_bytes=evolution_peak,
                peak_through_scoring_bytes=peak_rss(), native_score=native, column_score=final)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('--ideal-24', type=Path)
    p.add_argument('--worker', type=int, choices=(3, 5, 6))
    args = p.parse_args()
    if args.worker:
        result = run(args.source, args.ideal_24, args.worker, 64 if args.worker == 3 else 32)
    else:
        command = [sys.executable, __file__, *sys.argv[1:], '--worker']
        env = single_thread_env()
        result = dict(rss_limit_bytes=LIMIT, thread_env={k: env[k] for k in (
            'VECLIB_MAXIMUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS')},
            runs=[guarded_worker([*command, str(n)], env) for n in (3, 5, 6)])
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
