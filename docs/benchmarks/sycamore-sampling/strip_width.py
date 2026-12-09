"""Widen the same four-row Sycamore patch one whole column at a time."""
import argparse
import json
import math
from pathlib import Path
import resource
import sys
import time

import cirq
import numpy as np
from scipy.linalg import eigh

from depth_reference import DIGEST, load_circuit
from strip_mps import StripMPS


def half_matrices(tensors):
    sizes = [a.shape[1] for a in tensors]
    cut = min(range(1, len(sizes)), key=lambda i: (
        (math.prod(sizes[:i]) + math.prod(sizes[i:])) * tensors[i].shape[0]))
    left = np.ones((1, 1), dtype=np.complex128)
    for a in tensors[:cut]:
        left = (left @ a.reshape(a.shape[0], -1)).reshape(-1, a.shape[2])
    right = np.ones((1, 1), dtype=np.complex128)
    for a in reversed(tensors[cut:]):
        right = (a.reshape(-1, a.shape[2]) @ right).reshape(a.shape[0], -1)
    return left, right


def score(ideal, tensors):
    left, right = half_matrices(tensors)
    ref = ideal.reshape(len(left), -1)
    norm = cross = worst = 0.
    overlap = 0j
    row_chunk = max(1, 65536 // right.shape[1])
    for start in range(0, len(left), row_chunk):
        expected = ref[start:start + row_chunk]
        actual = left[start:start + row_chunk] @ right
        overlap += np.vdot(expected, actual)
        p, q = abs(expected)**2, abs(actual)**2
        norm += q.sum()
        cross += np.vdot(p, q)
        worst = max(worst, abs(expected - actual).max())
    np.testing.assert_allclose(norm, 1, rtol=0, atol=2e-12)
    return dict(squared_overlap=float(abs(overlap)**2), expected_xeb=float(ideal.size * cross - 1),
                max_abs_amplitude_error=float(worst))


def cut_spectra(ideal, dims, ranks):
    report = []
    for i in range(1, len(dims)):
        mat = ideal.reshape(math.prod(dims[:i]), -1)
        # Use the smaller reduced density matrix. Conjugating every entry
        # preserves its real eigenvalues when we take the right side.
        a = mat if mat.shape[0] <= mat.shape[1] else mat.T
        gram = a @ a.conj().T
        weights = np.linalg.eigvalsh(gram)[::-1]
        np.testing.assert_allclose(weights.sum(), 1, rtol=0, atol=2e-12)
        report.append(dict(after_site=i, dimension=len(weights),
                           mass={str(k):float(weights[:k].sum()) for k in ranks}))
    return report


def compress_reference(ideal, dims, cap):
    """Sequentially project onto the leading left singular vectors."""
    tensors = []
    rest = ideal.reshape(1, -1)
    for d in dims[:-1]:
        m = rest.reshape(rest.shape[0] * d, -1)
        keep = min(cap, *m.shape)
        if keep == m.shape[0]:
            u = np.eye(keep, dtype=m.dtype)
            rest = m
        elif keep == m.shape[1]:
            u, rest = np.linalg.qr(m)
        else:
            left = m.shape[0] <= m.shape[1]
            gram = m @ m.conj().T if left else m.conj().T @ m
            weights, basis = eigh(gram, subset_by_index=(len(gram) - keep, len(gram) - 1),
                                  driver="evr", overwrite_a=True)
            if not np.isfinite(weights).all():
                raise ArithmeticError("Non-finite Schmidt weights in TT-SVD")
            if left:
                u = basis
                rest = u.conj().T @ m
            else:
                # QR recovers an orthonormal left basis even for zero weights.
                u, r = np.linalg.qr(m @ basis)
                rest = r @ basis.conj().T
        tensors.append(u.reshape(-1, d, keep))
    tensors.append((rest / np.linalg.norm(rest)).reshape(-1, dims[-1], 1))
    return tensors


def geometry(source, columns, orientation):
    wires, moments = load_circuit(source)
    patch = [w for w in wires if 3 <= w.row <= 6 and 8 - columns <= w.col < 8]
    if len(patch) != 4 * columns:
        raise ValueError("incomplete rectangle")
    group_key = (lambda q: q.col) if orientation == "columns" else (lambda q: q.row)
    groups = [[q for q in patch if group_key(q) == k] for k in sorted(set(map(group_key, patch)))]
    order = [q for group in groups for q in group]
    dims = [1 << len(group) for group in groups]
    inside = set(patch)
    circuit = cirq.Circuit(cirq.Moment(op for op in m if inside.issuperset(op.qubits)) for m in moments)
    return wires, groups, order, dims, circuit


def pilot_losses(groups, circuit, cap=32):
    losses = [dict(splits=0, significant=0, first_loss_moment=None, max_loss=0., sum_loss=0.)
              for _ in groups[:-1]]
    moment_index = 0

    def observe(cut, singular_values):
        loss = float(np.dot(singular_values[cap:], singular_values[cap:]))
        row = losses[cut]
        row['splits'] += 1
        row['sum_loss'] += loss
        row['max_loss'] = max(row['max_loss'], loss)
        if loss > 1e-12:
            row['significant'] += 1
            if row['first_loss_moment'] is None:
                row['first_loss_moment'] = moment_index

    def counted():
        nonlocal moment_index
        for moment_index, moment in enumerate(circuit, start=1):
            yield moment

    start = time.perf_counter()
    model = StripMPS(groups, cap, observe_spectrum=observe)
    model.evolve(counted(), schedule="paired")
    return dict(cap=cap, seconds=time.perf_counter() - start, cuts=losses)


def evaluate(ideal, groups, circuit, cap, schedules):
    runs = []
    for schedule in schedules:
        model = StripMPS(groups, cap)
        start = time.perf_counter()
        model.evolve(circuit, schedule=schedule)
        seconds = time.perf_counter() - start
        before = score(ideal, model.a)
        evolved_bytes = model.storage_bytes
        model.round_bonds(32)
        after = score(ideal, model.a)
        runs.append(dict(schedule=schedule, evolution_seconds=seconds, splits=model.splits,
                         evolution_tensor_bytes=evolved_bytes, final_tensor_bytes=model.storage_bytes,
                         before=before, after=after))
    return runs


def run(source, columns, cap, orientation, schedules):
    wires, groups, order, dims, circuit = geometry(source, columns, orientation)
    start = time.perf_counter()
    ideal = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
        circuit, qubit_order=order).final_state_vector
    np.testing.assert_allclose(np.linalg.norm(ideal), 1, rtol=0, atol=2e-12)
    reference_seconds = time.perf_counter() - start
    spectra = cut_spectra(ideal, dims, [32, cap])
    final_only = score(ideal, compress_reference(ideal, dims, 32))
    assert final_only["squared_overlap"] <= min(c["mass"]["32"] for c in spectra) + 2e-12
    runs = evaluate(ideal, groups, circuit, cap, schedules)
    for trial in runs:
        if cap >= max(c["dimension"] for c in spectra):
            assert trial["before"]["max_abs_amplitude_error"] < 1e-12
        assert trial["after"]["squared_overlap"] <= min(c["mass"]["32"] for c in spectra) + 2e-12
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    if rss > 4 * 1024**3:
        raise MemoryError("worker peak RSS exceeded 4 GiB")
    return dict(source_sha256=DIGEST, qubits=len(order), row_start=3, col_start=8-columns,
                columns=columns, orientation=orientation, cycles=20, moments=len(circuit),
                origin_wire_order=[wires.index(q) for q in order],
                gates=sum(1 for _ in circuit.all_operations()), cap=cap, readout_cap=32,
                reference_seconds=reference_seconds, spectra=spectra, final_only=final_only,
                runs=runs, peak_including_reference_bytes=rss)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--columns", type=int, choices=(4, 5, 6), required=True)
    parser.add_argument("--orientation", choices=("rows", "columns"), default="columns")
    parser.add_argument("--cap", type=int, choices=(128, 192), default=192)
    parser.add_argument("--pilot-only", action="store_true", help="measure rank-32 truncation losses without a dense reference")
    parser.add_argument("--schedules", nargs="+", choices=("by-cut", "paired", "cost-paired", "rank-paired"),
                        default=("by-cut", "paired"), help="compression schedules to compare")
    args = parser.parse_args()
    if args.pilot_only:
        _, groups, _, _, circuit = geometry(args.source, args.columns, args.orientation)
        result = pilot_losses(groups, circuit)
        result.update(columns=args.columns, orientation=args.orientation, source_sha256=DIGEST)
    else:
        result = run(args.source, args.columns, args.cap, args.orientation, args.schedules)
    print(json.dumps(result, allow_nan=False))
