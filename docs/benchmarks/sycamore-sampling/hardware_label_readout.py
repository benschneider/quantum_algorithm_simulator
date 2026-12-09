"""Compare frozen approximate probabilities on all Sunway hardware labels."""

import argparse
from itertools import islice
import json
from pathlib import Path
import sys
from time import perf_counter
from zipfile import ZipFile

import numpy as np

from depth_reference import DIGEST, load_circuit
from hardware_reference import ARCHIVE_HASH, require_digest
from strip_full import CAP, guarded_worker, peak_rss
from strip_window_full import single_thread_env


def amplitudes(state, logical_wires, addresses, *, left_is_q0):
    # Python parses each printed binary label most significant digit first.
    n = len(logical_wires)
    offsets = {
        wire: n - 1 - i if left_is_q0 else i for i, wire in enumerate(logical_wires)
    }
    env = np.ones((len(addresses), 1), dtype=np.complex128)
    for tensor, group in zip(state.a, state.groups, strict=True):
        indices = np.zeros(len(addresses), dtype=np.intp)
        for q in group:
            indices = 2 * indices + ((addresses >> offsets[q]) & 1).astype(np.intp)
        perm = np.argsort(indices, kind="stable")
        boundaries = np.flatnonzero(np.diff(indices[perm])) + 1
        out = np.empty((len(addresses), tensor.shape[-1]), dtype=env.dtype)
        for chunk in np.split(perm, boundaries):
            out[chunk] = env[chunk] @ np.ascontiguousarray(
                tensor[:, indices[chunk[0]], :]
            )
        env = out
    return env[:, 0]


def worker(source, archive, method):
    wires, moments = load_circuit(source)
    groups = [
        sorted((q for q in wires if q.col == c), key=lambda q: q.row)
        for c in sorted({q.col for q in wires})
    ]
    if method == "frozen-million":
        from strip_moving import evolve_moving

        state, _ = evolve_moving(groups, moments, CAP)
    else:
        from strip_sequential_route import evolve

        state, _ = evolve(groups, moments, CAP)
    # Only open the ideal probability data after constructing the candidate.
    require_digest(archive, ARCHIVE_HASH)
    begin = perf_counter()
    count = 0
    totals = np.zeros((2, 5))
    with ZipFile(archive) as z, z.open("amps3M_all.txt") as f:
        while lines := list(islice(f, 16384)):
            fields = [line.split() for line in lines]
            x = np.fromiter(
                (int(a, 2) for a, _, _ in fields), np.uint64, count=len(fields)
            )
            p = np.fromiter(
                (float(s) for _, _, s in fields), float, count=len(fields)
            ) * (1 << len(wires))
            for j, left_is_q0 in enumerate((True, False)):
                q = abs(amplitudes(state, wires, x, left_is_q0=left_is_q0)) ** 2 * (
                    1 << len(wires)
                )
                totals[j] += [p.sum(), q.sum(), p @ p, q @ q, p @ q]
            count += len(lines)
    if count != 3_000_000:
        raise ValueError("unexpected hardware label count")
    reports = []
    for j, (p, q, pp, qq, pq) in enumerate(totals / count):
        cov = pq - p * q
        reports.append(
            dict(
                leftmost_label_wire=0 if j == 0 else len(wires) - 1,
                mean_scaled_ideal_probability=p,
                mean_scaled_model_probability=q,
                scaled_covariance=cov,
                pearson_r=cov / np.sqrt((pp - p * p) * (qq - q * q)),
            )
        )
    return dict(
        method=method,
        label_count=count,
        orientations=reports,
        readout_seconds=perf_counter() - begin,
        source_sha256=DIGEST,
        archive_sha256=ARCHIVE_HASH,
        peak_bytes=peak_rss(),
        unrestricted_model_xeb=None,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("archive", type=Path)
    methods = ("frozen-million", "sequential-native")
    p.add_argument("--worker", choices=methods, help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.worker:
        report = worker(args.source, args.archive, args.worker)
    else:
        cmd = [
            sys.executable,
            __file__,
            str(args.source),
            str(args.archive),
            "--worker",
        ]
        rows = [guarded_worker([*cmd, m], single_thread_env()) for m in methods]
        report = dict(
            runs=rows,
            scope="Probability correlation across published hardware labels in both possible bit orders.",
        )
    print(json.dumps(report, indent=2, allow_nan=False))
