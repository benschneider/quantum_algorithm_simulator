"""Compare column-group MPS and column-major one-wire MPS against dense Cirq.

VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python strip_validate.py SOURCE.py > strip_validation.json
"""
import argparse
import json
import multiprocessing as mp
import os
import platform
import resource
import sys
import tempfile
import time
from pathlib import Path

import cirq
import numpy as np

from approx_sample import Chain, dense_state, draws
from depth_reference import DIGEST, load_circuit
from strip_mps import StripMPS


def exact_state(wires, circuit):
    sim = cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
    return sim.simulate(circuit, qubit_order=wires).final_state_vector


def small_controls():
    wires = cirq.LineQubit.range(6)
    a, b, c, d, e, f = wires
    groups = [[f, c], [a, e, b], [d]]
    circuit = cirq.Circuit([
        cirq.Moment(cirq.ry(0.29 + 0.23 * k)(w) for k, w in enumerate(wires)),
        cirq.Moment([cirq.CNOT(c, f), cirq.CNOT(b, a)]),
        cirq.Moment([cirq.CNOT(e, f), cirq.ISWAP(c, a)**0.6]),
        cirq.Moment([cirq.CNOT(d, b), cirq.rz(-0.4)(c)]),
        cirq.Moment([cirq.CNOT(f, a), cirq.CNOT(e, d)]),
        cirq.Moment([cirq.SWAP(c, f), cirq.ISWAP(b, e)**0.23]),
    ])
    ideal = exact_state(wires, circuit)
    results = []
    for cap in (8, 1):
        grouped = StripMPS(groups, cap, kernel="expanded")
        grouped.evolve(circuit)
        chain = grouped.to_chain(wires)
        state = dense_state(chain)
        error = float(np.max(abs(state - ideal)))
        if cap == 8:
            np.testing.assert_allclose(state, ideal, atol=1e-12, rtol=0)
        elif error < 1e-4:
            raise AssertionError("cap-one control did not exercise truncation")
        np.testing.assert_allclose(np.linalg.norm(state), 1, atol=1e-12, rtol=0)
        for tensor in chain.a[1:]:
            matrix = tensor.reshape(tensor.shape[0], -1)
            np.testing.assert_allclose(matrix @ matrix.conj().T, np.eye(len(matrix)),
                                       atol=1e-12, rtol=0)

        # The shared sampler emits logical wire order even when the physical
        # chain interleaves those wires. Read the first printed bit as the MSB.
        shots = draws(chain, np.random.default_rng(98765), 65536)
        indices = (shots[:, :-1] - ord("0")) @ (1 << np.arange(5, -1, -1))
        frequencies = np.bincount(indices, minlength=len(state)) / len(shots)
        sampling_error = float(np.max(abs(frequencies - abs(state)**2)))
        if sampling_error > 0.01:
            raise AssertionError(f"empirical Born sampling error {sampling_error}")
        results.append({"cap": cap, "max_abs_amplitude_error_vs_dense": error,
                        "norm_squared": float(np.vdot(state, state).real),
                        "max_abs_frequency_error_vs_own_state_65536_shots": sampling_error})
    return results


def peak_rss_bytes():
    raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return raw if sys.platform == "darwin" else raw * 1024


def measure_trial(task):
    mode, cap, wires, groups, circuit, reference = task
    start = time.perf_counter()
    if mode == "grouped_columns":
        grouped = StripMPS(groups, cap, kernel="expanded")
        grouped.evolve(circuit)
        evolved = time.perf_counter()
        evolution_rss = peak_rss_bytes()
        storage = grouped.storage_bytes
        counters = {"group_splits": grouped.splits}
        chain = grouped.to_chain(wires)
    else:
        chain = Chain(len(wires), cap, "restore")
        chain.wire_at = [wires.index(w) for group in groups for w in group]
        chain.site_of = [chain.wire_at.index(i) for i in range(len(wires))]
        chain.evolve(wires, circuit)
        evolved = time.perf_counter()
        evolution_rss = peak_rss_bytes()
        storage = sum(t.nbytes for t in chain.a)
        counters = {"routing_swaps": chain.routing_swaps}

    prepared = time.perf_counter()
    prepared_rss = peak_rss_bytes()
    # Read the reference only after recording preparation RSS, so dense
    # probability arrays do not inflate the reported method-level peak.
    ideal = np.load(reference, mmap_mode="r")
    state = dense_state(chain)
    p = abs(ideal)**2
    q = abs(state)**2
    np.testing.assert_allclose(q.sum(), 1, atol=1e-12, rtol=0)
    return {"method": mode, "cap": cap, **counters,
            "evolution_seconds": evolved - start,
            "to_sampling_chain_seconds": prepared - evolved if mode == "grouped_columns" else 0.0,
            "evolution_tensor_bytes": storage,
            "sampling_chain_tensor_bytes": sum(t.nbytes for t in chain.a),
            "max_sampling_chain_bond": max(t.shape[-1] for t in chain.a),
            "peak_process_rss_through_evolution_bytes": evolution_rss,
            "peak_process_rss_through_sampling_chain_bytes": prepared_rss,
            "exact_mean_linear_xeb": float(len(p) * (p @ q) - 1),
            "pure_state_overlap_squared": float(abs(np.vdot(ideal, state))**2),
            "total_variation": float(0.5 * np.sum(abs(p - q))),
            "norm_squared": float(q.sum()),
            "peak_process_rss_through_dense_scoring_bytes": peak_rss_bytes()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    args = parser.parse_args()
    controls = small_controls()
    source_wires, moments = load_circuit(args.source)
    wires = [q for q in source_wires if 3 <= q.row <= 6 and 3 <= q.col <= 7]
    groups = [sorted((q for q in wires if q.col == col), key=lambda q: q.row)
              for col in range(3, 8)]
    assert [len(group) for group in groups] == [4] * 5
    keep = set(wires)
    circuit = cirq.Circuit(cirq.Moment(op for op in moment if keep.issuperset(op.qubits))
                           for moment in moments)
    assert len(circuit) == 81
    start = time.perf_counter()
    exact = exact_state(wires, circuit)
    dense_seconds = time.perf_counter() - start
    p = abs(exact)**2
    np.testing.assert_allclose(p.sum(), 1, atol=1e-12, rtol=0)
    with tempfile.TemporaryDirectory() as td:
        reference = Path(td) / "center.npy"
        np.save(reference, exact)
        methods = [("grouped_columns", cap) for cap in (8, 16, 32, 64)]
        methods.append(("one_wire_column_major_restore", 32))
        tasks = [(mode, cap, wires, groups, circuit, reference) for mode, cap in methods]
        # A fresh spawned process for each method and cap makes high-water
        # memory independent of previous trials and of dense reference creation.
        with mp.get_context("spawn").Pool(1, maxtasksperchild=1) as worker:
            trials = worker.map(measure_trial, tasks, chunksize=1)

    ops = list(circuit.all_operations())
    print(json.dumps({
        "source_sha256": DIGEST,
        "patch": "4 rows (3..6), 5 columns (3..7), induced gates only",
        "cycles": 20, "moments": len(circuit), "qubits": len(wires),
        "one_wire_gates": sum(len(op.qubits) == 1 for op in ops),
        "two_wire_gates": sum(len(op.qubits) == 2 for op in ops),
        "logical_wires": [{"source_index": source_wires.index(q), "row": q.row, "col": q.col}
                          for q in wires],
        "column_groups_source_indices": [[source_wires.index(q) for q in group] for group in groups],
        "ideal_self_linear_xeb": float(len(p) * (p @ p) - 1),
        "dense_reference_seconds": dense_seconds,
        "small_controls": controls,
        "trials": trials,
        "rss_scope": "Fresh process per trial. Peaks include Python, imports and input data. Dense scoring starts after sampling-chain preparation.",
        "storage_scope": "Sum of final tensor array bytes, excluding object overhead and temporary workspace.",
        "python": platform.python_version(), "cirq": cirq.__version__, "numpy": np.__version__,
        "platform": platform.platform(),
        "thread_env": {k: os.environ.get(k) for k in
                       ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")},
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
