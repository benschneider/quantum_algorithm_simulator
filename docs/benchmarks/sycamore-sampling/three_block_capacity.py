"""Compare three adjacent eight-wire Tucker arms to six four-wire MPS sites.

Both compressions receive the same exactly evolved state. Neither comparison
measures approximate gate evolution. Run with one BLAS thread.
"""

import argparse
import hashlib
import itertools
import json
import os
import platform
from pathlib import Path
import resource
import sys
import time

import cirq
import numpy as np

from depth_reference import DIGEST, load_circuit
from strip_width import compress_reference, score


def arm_eigensystem(state, axis):
    """Squared Schmidt weights and left vectors of one arm versus the rest."""
    unfolding = np.moveaxis(state, axis, 0).reshape(state.shape[axis], -1)
    gram = np.zeros((len(unfolding), len(unfolding)), dtype=state.dtype)
    for start in range(0, unfolding.shape[1], 4096):
        block = np.ascontiguousarray(unfolding[:, start:start + 4096])
        gram += block @ block.conj().T
    weights, vectors = np.linalg.eigh(gram)
    return weights[::-1], vectors[:, ::-1]


def budget_ranks(masses, coefficients):
    """Maximize the single-arm ceiling under the budget and at exact parity.

    The squared overlap of any normalized Tucker approximation is at most the
    retained Schmidt mass on each arm. For fixed first and second ranks, the
    largest affordable third rank maximizes this upper bound.
    """
    da, db, dc = (len(mass) for mass in masses)
    exact = best = None
    for a, b in itertools.product(range(1, da + 1), range(1, db + 1)):
        c = min(dc, (coefficients - da * a - db * b) // (dc + a * b))
        if c < 1:
            continue
        ranks = (a, b, c)
        used = da * a + db * b + dc * c + a * b * c
        ceiling = min(float(mass[k - 1]) for mass, k in zip(masses, ranks))
        item = (ceiling, used, ranks)
        if best is None or item > best:
            best = item
        if used == coefficients and (exact is None or item > exact):
            exact = item
    if exact is None:
        raise ValueError("No three-arm factorization exactly fills this tensor budget")
    return exact, best


def sequential_tucker(state, ranks, first_vectors):
    """Left-to-right sequentially truncated HOSVD with an orthonormal frame."""
    rest = state
    factors = []
    for axis, rank in enumerate(ranks):
        vectors = first_vectors if axis == 0 else arm_eigensystem(rest, axis)[1]
        factor = vectors[:, :rank].copy()
        projected = np.tensordot(factor.conj().T, rest, axes=([1], [axis]))
        rest = np.moveaxis(projected, 0, axis)
        factors.append(factor)
    norm = np.linalg.norm(rest)
    return factors, rest / norm, float(norm**2)


def slabs(factors, core, rows=2):
    left, middle, right = factors
    suffix = (core @ right.T).reshape(core.shape[0], -1)
    for start in range(0, len(left), rows):
        block = (left[start:start + rows] @ suffix).reshape(-1, core.shape[1], len(right))
        yield start, middle @ block


def tucker_score(state, factors, core):
    overlap = 0j
    norm = cross = 0.
    for start, actual in slabs(factors, core):
        ref = state[start:start + len(actual)]
        overlap += np.vdot(ref, actual)
        q = abs(actual)**2
        norm += q.sum()
        cross += np.vdot(abs(ref)**2, q)
    np.testing.assert_allclose(norm, 1, rtol=0, atol=2e-12)
    return dict(squared_overlap=float(abs(overlap)**2), expected_xeb=float(state.size * cross - 1))


def measure_tucker(ideal, masses, first_vectors, candidate):
    ceiling, count, ranks = candidate
    factors, core, retained = sequential_tucker(ideal, ranks, first_vectors)
    achieved = tucker_score(ideal, factors, core)
    np.testing.assert_allclose(achieved["squared_overlap"], retained, rtol=0, atol=2e-12)
    if retained > ceiling + 2e-12:
        raise AssertionError("Tucker overlap exceeds a single-arm Schmidt ceiling")
    stored = sum(f.nbytes for f in factors) + core.nbytes
    if stored != ideal.itemsize * count:
        raise AssertionError("Tucker array bytes differ from the rank-based prediction")
    return dict(ranks=ranks, tensor_bytes=stored,
                per_arm_schmidt_mass=[float(m[k - 1]) for m, k in zip(masses, ranks)],
                sequential_hosvd=achieved)


def peak_rss():
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def run(source, caps, save_reference=None):
    original, moments = load_circuit(source)
    order = sorted((q for q in original if 3 <= q.row <= 6 and 2 <= q.col <= 7),
                   key=lambda q: (q.col, q.row))
    if len(order) != 24:
        raise ValueError("Expected a complete four-row, six-column patch")
    keep = set(order)
    circuit = cirq.Circuit(cirq.Moment(op for op in moment if keep.issuperset(op.qubits))
                           for moment in moments)
    started = time.perf_counter()
    ideal = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
        circuit, qubit_order=order).final_state_vector.reshape(256, 256, 256)
    np.testing.assert_allclose(np.linalg.norm(ideal), 1, rtol=0, atol=2e-12)
    dense_seconds = time.perf_counter() - started
    saved_npy_sha256 = None
    if save_reference is not None:
        with save_reference.open("xb") as output:
            np.save(output, ideal.reshape(-1), allow_pickle=False)
        with save_reference.open("rb") as saved:
            saved_npy_sha256 = hashlib.file_digest(saved, "sha256").hexdigest()
    eigensystems = [arm_eigensystem(ideal, axis) for axis in range(3)]
    masses = [np.cumsum(weights) for weights, _ in eigensystems]
    for mass in masses:
        np.testing.assert_allclose(mass[-1], 1, rtol=0, atol=2e-12)

    runs = []
    for cap in caps:
        tensors = compress_reference(ideal, [16] * 6, cap)
        coefficients = sum(tensor.size for tensor in tensors)
        mps = score(ideal, tensors)
        exact, best = budget_ranks(masses, coefficients)
        matched = measure_tucker(ideal, masses, eigensystems[0][1], exact)
        mps_bytes = sum(tensor.nbytes for tensor in tensors)
        if matched["tensor_bytes"] != mps_bytes:
            raise AssertionError("Tucker and MPS stored tensor bytes differ")
        affordable = (matched if best == exact
                      else measure_tucker(ideal, masses, eigensystems[0][1], best))
        runs.append(dict(mps_cap=cap, mps_tensor_bytes=mps_bytes,
                         mps_bonds=[t.shape[2] for t in tensors[:-1]], mps_final_tt_svd=mps,
                         tucker_exact_parity=matched, tucker_within_budget=affordable,
                         tucker_overlap_ceiling_all_ranks_within_budget=best[0]))
    rss = peak_rss()
    if rss > 4 * 1024**3:
        raise MemoryError("Process high-water mark exceeded 4 GiB")
    return dict(source_sha256=DIGEST, saved_npy_sha256=saved_npy_sha256, patch="rows 3..6, columns 2..7, induced operations",
                cycles=20, moments=len(circuit), gates=sum(1 for _ in circuit.all_operations()),
                source_wire_order=[original.index(q) for q in order], arm_columns=[[2, 3], [4, 5], [6, 7]],
                comparison="Final-state compression of an exact complex128 reference only. "
                           "No Tucker gate evolution or sampling benchmark.",
                storage="Complex128 core and factor arrays or MPS site arrays, excluding workspace.",
                rank_rule="Maximize the least exact single-arm "
                          "Schmidt mass, once at exact byte parity and once under the MPS byte ceiling. "
                          "This mass bounds squared overlap, not XEB. "
                          "Achieved Tucker metrics use sequential left-to-right projections.",
                runs=runs, dense_reference_seconds=dense_seconds, total_seconds=time.perf_counter() - started,
                peak_process_rss_bytes=rss, numpy=np.__version__, cirq=cirq.__version__,
                python=platform.python_version(), platform=platform.platform(),
                thread_env={k: os.environ.get(k) for k in (
                    "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--caps", type=int, nargs="+", default=[32, 192], choices=[32, 192])
    parser.add_argument("--save-reference", type=Path,
                        help="Write a new .npy with flat complex128 amplitudes, most significant "
                             "wire first, ordered by ascending column then ascending row.")
    args = parser.parse_args()
    print(json.dumps(run(args.source, args.caps, args.save_reference), indent=2, allow_nan=False))
