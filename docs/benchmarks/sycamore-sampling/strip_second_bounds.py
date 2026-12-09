"""Exact per-cut fidelity ceilings for the incoming MPS at the second switch on patches."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from depth_reference import DIGEST
from strip_factor_refined_route import convert
from strip_full import guarded_worker, peak_rss
from strip_hold_layout import excursion, layouts
from strip_moving import evolve_moving
from strip_moving_direct import flatten, reorder
from strip_width import geometry, half_matrices
from strip_window_full import single_thread_env


def spectrum_at_cut(vector, left_bits):
    a = vector.reshape(1 << left_bits, -1)
    if a.shape[0] > a.shape[1]:
        a = a.T
    eigen = np.linalg.eigvalsh(a @ a.conj().T)[::-1]
    if eigen[-1] < -1e-12 or abs(eigen.sum() - 1) > 2e-12:
        raise ArithmeticError("invalid normalized reduced spectrum")
    return eigen.clip(min=0)


def patch(source, width):
    _, groups, _, _, moments = geometry(source, width // 4, "columns")
    start, _ = excursion(groups, moments)
    cap = 64 if width == 12 else 32
    state, _ = evolve_moving(
        groups, moments[:start], cap, return_to_columns=False, regroup_fn=convert
    )
    target = layouts(groups)[0]
    left, right = half_matrices(state.a)
    v = reorder((left @ right).ravel(), flatten(state.groups), flatten(target))
    cuts = []
    for left_bits in np.cumsum([len(g) for g in target[:-1]]):
        s = spectrum_at_cut(v, int(left_bits))
        cuts.append(
            dict(
                left_bits=int(left_bits),
                purity=float(s @ s),
                top_mass={str(k): float(s[:k].sum()) for k in (32, 64, 128)},
            )
        )
    return dict(
        source_sha256=DIGEST,
        qubits=width,
        incoming_cap=cap,
        after_moments=start,
        target_cut_spectra=cuts,
        peak_bytes=peak_rss(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--worker", choices=(12, 20, 24), type=int)
    args = parser.parse_args()
    if args.worker:
        result = patch(args.source, args.worker)
    else:
        command = [sys.executable, __file__, str(args.source), "--worker"]
        result = dict(
            runs=[
                guarded_worker([*command, str(n)], single_thread_env())
                for n in (12, 20, 24)
            ]
        )
    print(json.dumps(result, indent=2, allow_nan=False))
