"""Measure exact eight-moment targets on a bounded, dense Sycamore patch."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

import cirq
import numpy as np

from depth_reference import DIGEST
from strip_mps import StripMPS
from strip_width import compress_reference, geometry, half_matrices, score


IDEAL_24_SHA256 = "bc60b98bb46736050347b7178756dc98ef7211e70f8b771531d313edc6f21479"


def peak_bytes():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss * (1 if sys.platform == "darwin" else 1024)


def check_norm(vector):
    norm = float(np.linalg.norm(vector))
    np.testing.assert_allclose(norm, 1., rtol=0., atol=2e-12)
    return norm


def evolve(groups, order, dims, moments):
    simulator = cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
    model = StripMPS(groups, 128)
    windows = []
    for offset in range(0, len(moments), 8):
        began = time.perf_counter()
        left, right = half_matrices(model.a)
        initial = (left @ right).ravel()
        initial_norm = check_norm(initial)
        source_window = moments[offset:offset + 8]
        target = simulator.simulate(source_window, qubit_order=order,
                                    initial_state=initial).final_state_vector
        del initial, left, right
        target_norm = check_norm(target)
        evolved = time.perf_counter()
        model.a = compress_reference(target, dims, 128)
        # TT-SVD leaves the orthogonality center in the last tensor.
        model.center = len(model.a) - 1
        del target
        windows.append(dict(first_moment=offset + 1, last_moment=offset + len(source_window),
                            incoming_norm=initial_norm, target_norm=target_norm,
                            target_seconds=evolved - began,
                            compression_seconds=time.perf_counter() - evolved))
    return model, windows


def run(source, columns, ideal_path=None):
    if columns not in (3, 5, 6) or (columns == 6) != (ideal_path is not None):
        raise ValueError("use 3, 5 or 6 columns and supply the cached ideal only for 6")
    wires, groups, order, dims, moments = geometry(source, columns, "columns")
    began = time.perf_counter()
    model, windows = evolve(groups, order, dims, moments)
    evolved = time.perf_counter()
    evolution_peak = peak_bytes()
    # Complete both candidate states before opening or evolving the independent ideal.
    retained = list(model.a)
    model.round_bonds(32)
    rounded = time.perf_counter()
    if ideal_path is None:
        ideal = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            moments, qubit_order=order).final_state_vector
        reference_sha256 = None
    else:
        with ideal_path.open("rb") as f:
            reference_sha256 = hashlib.file_digest(f, "sha256").hexdigest()
        if reference_sha256 != IDEAL_24_SHA256:
            raise ValueError("independent reference digest mismatch")
        ideal = np.load(ideal_path, mmap_mode="r")
    check_norm(ideal)
    before, after = score(ideal, retained), score(ideal, model.a)
    if columns == 3 and max(before["max_abs_amplitude_error"], after["max_abs_amplitude_error"]) > 2e-12:
        raise ArithmeticError("untruncated control disagrees with the full circuit")
    peak = peak_bytes()
    if peak >= 4 * 1024**3:
        raise MemoryError("worker peak RSS reached 4 GiB")
    return dict(source_sha256=DIGEST, reference_file_sha256=reference_sha256, qubits=len(order),
                columns=columns, orientation="columns", origin_wire_order=[wires.index(w) for w in order],
                moments=len(moments), gates=sum(1 for _ in moments.all_operations()), window=8,
                target="dense Cirq complex128 from incoming MPS", cap=128, sweeps=0, readout_cap=32,
                evolution_seconds=evolved - began, readout_round_seconds=rounded - evolved,
                reference_and_scoring_seconds=time.perf_counter() - rounded,
                evolution_peak_bytes=evolution_peak, peak_through_scoring_bytes=peak,
                before_readout_compression=before, final=after, windows=windows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--columns", type=int, choices=(3, 5, 6), required=True)
    parser.add_argument("--ideal", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.source, args.columns, args.ideal), allow_nan=False))
