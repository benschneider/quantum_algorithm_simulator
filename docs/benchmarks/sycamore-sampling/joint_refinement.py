"""Price, slice and locally reorder a joint probability contraction after each cut."""

import argparse
from pathlib import Path
import json
import resource
import sys
from time import perf_counter

import cotengra as ct
import numpy as np

from joint_outputs import CAP, WORK, check_distribution
from observable_contraction import cone_for, output_network
from depth_reference import DIGEST, load_circuit


def process_peak_bytes():
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def refine(prefix, targets, work_limit):
    start = perf_counter()
    ws, ops = cone_for(prefix, targets)
    arrays, labels, output = output_network(ws, ops, targets)
    sizes = {i: 2 for axes in labels for i in axes}
    best = None
    for seed in (7, 17, 41, 71, 137, 221, 349, 419):
        tree = ct.array_contract_tree(
            labels,
            output,
            sizes,
            optimize=ct.RandomGreedyOptimizer(
                max_repeats=24, seed=seed, parallel=False, accel=False
            ),
        )
        tree.subtree_reconfigure_(subtree_size=8, maxiter=80, seed=seed)
        for j in range(9):
            size, work = 16 * int(tree.peak_size()), int(tree.contraction_cost())
            if best is None or size < best[0]:
                best = size, work
            if size <= CAP and work <= work_limit:
                ready = perf_counter()
                z = np.asarray(tree.contract(arrays)).ravel()
                elapsed = perf_counter() - ready
                assert np.max(abs(z.imag)) < 1e-11
                return dict(
                    tree_bytes=size,
                    terms=work,
                    slices=int(tree.nslices),
                    seed=seed,
                    plan_s=ready - start,
                    contraction_s=elapsed,
                    peak_rss_before_reference=process_peak_bytes(),
                    p=z.real.tolist(),
                    **check_distribution(
                        prefix, targets, z.real, refine_reference=work_limit > WORK
                    ),
                )
            if j < 8:
                tree.slice_(
                    target_slices=2, max_repeats=8, seed=seed + j, allow_outer=False
                )
                tree.subtree_reconfigure_(subtree_size=8, maxiter=60, seed=seed + j)
    return dict(
        status="declined",
        smallest_tree_bytes=best[0],
        terms_at_smallest_size=best[1],
        plan_s=perf_counter() - start,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--work", type=int, default=WORK)
    parser.add_argument("--steps", type=int, nargs="+", default=[50, 58])
    args = parser.parse_args()
    wires, moments = load_circuit(args.source)
    # Choose the pair with the smallest union of two-wire gate histories
    # at each depth (ties resolved in wire order), before inspecting its probabilities.
    rows = []
    for step in args.steps:
        history = []
        for target in wires:
            seen, pairs = {target}, set()
            for t, layer in reversed(list(enumerate(moments[:step]))):
                hit = [
                    (j, op)
                    for j, op in enumerate(layer)
                    if not seen.isdisjoint(op.qubits)
                ]
                seen.update(q for _, op in hit for q in op.qubits)
                pairs.update((t, j) for j, op in hit if len(op.qubits) == 2)
            history.append(pairs)
        gate_count, a, b = min(
            (len(history[a] | history[b]), a, b)
            for a in range(len(wires))
            for b in range(a + 1, len(wires))
        )
        rows.append(
            dict(
                step=step,
                wire_ids=[a, b],
                two_wire_gates=gate_count,
                **refine(moments[:step], [wires[a], wires[b]], args.work),
            )
        )
    print(
        json.dumps(
            dict(
                source_sha256=DIGEST,
                tensor_limit=CAP,
                work_limit=args.work,
                process_peak_rss_bytes=process_peak_bytes(),
                rows=rows,
            ),
            indent=2,
            allow_nan=False,
        )
    )
