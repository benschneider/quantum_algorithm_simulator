"""Share a contraction across all outcomes of a small group of measured wires."""

import argparse
import itertools
import json
import resource
import sys
from pathlib import Path
from statistics import median
from time import perf_counter

import cotengra as ct
import numpy as np

from depth_reference import DIGEST, load_circuit
from observable_contraction import cone_for, output_network, closed_control

CAP = 1 << 20
WORK = 25_000_000


def bench(wires, gates, targets, shared):
    outcomes = list(itertools.product((0, 1), repeat=len(targets)))
    # Closed networks have identical topology, so baseline planning is paid once.
    t0 = perf_counter()
    arrays, labels, output = output_network(wires, gates, targets)
    count = len(targets)
    projectors = arrays[-count:]
    if not shared:
        arrays[-count:] = [p[0] for p in projectors]
        labels[-count:] = [axes[1:] for axes in labels[-count:]]
        output = []
    tree = ct.array_contract_tree(
        labels,
        output,
        {i: 2 for row in labels for i in row},
        optimize=ct.RandomGreedyOptimizer(
            max_repeats=24, seed=311, parallel=False, accel=False
        ),
    )
    repeats = 1 if shared else len(outcomes)
    while 16 * tree.peak_size() > CAP and repeats * tree.contraction_cost() <= WORK:
        n = tree.nslices
        tree.slice_(target_slices=2 * n, seed=19, allow_outer=False)
        if tree.nslices == n:
            break
    work = int(tree.contraction_cost()) * repeats
    size = 16 * int(tree.peak_size())
    result = dict(
        tree_bytes=size,
        terms=work,
        slices=int(tree.nslices),
        plan_s=perf_counter() - t0,
    )
    if size > CAP or work > WORK:
        return result
    # Sequential baseline changes only the last projectors; reuse all other input arrays.
    dt = []
    for _ in range(3):
        start = perf_counter()
        if shared:
            z = np.asarray(tree.contract(arrays)).flatten()
        else:
            z = []
            for bits in outcomes:
                arrays[-count:] = [
                    p[bit] for p, bit in zip(projectors, bits, strict=True)
                ]
                z.append(tree.contract(arrays))
            z = np.asarray(z)
        dt.append(perf_counter() - start)
    assert np.max(np.abs(z.imag)) < 1e-10 and np.min(z.real) > -1e-12
    np.testing.assert_allclose(z.real.sum(), 1, atol=1e-11, rtol=0)
    result.update(p=z.real.tolist(), contraction_s=median(dt))
    return result


def run(moments, targets, step):
    wires, gates = cone_for(moments[:step], targets)
    closed = bench(wires, gates, targets, False)
    shared = bench(wires, gates, targets, True)
    row = dict(
        step=step,
        targets=[str(q) for q in targets],
        cone_wires=len(wires),
        closed=closed,
        shared=shared,
    )
    if "p" in shared and "p" in closed:
        np.testing.assert_allclose(closed["p"], shared["p"], rtol=0, atol=1e-11)
    computed = shared.get("p", closed.get("p"))
    if computed is not None:
        row.update(check_distribution(moments[:step], targets, computed))
    return row


def check_distribution(prefix, targets, computed, *, refine_reference=False):
    # Verify all four entries with Z_A, Z_B and Z_A Z_B using raw U and U†.
    assert len(targets) == 2
    controls = []
    for subset in ([targets[0]], [targets[1]], targets):
        ws, gs = cone_for(prefix, subset)
        controls.append(closed_control(ws, gs, subset, refine=refine_reference))
    if any("p1" not in c for c in controls):
        raise ValueError(f"Independent reference exceeds its budget: {controls}")
    m = [c["p1"] for c in controls[:2]]
    parity = controls[2]["p1"]
    p11 = (sum(m) - parity) / 2
    ref = [1 - sum(m) + p11, m[1] - p11, m[0] - p11, p11]
    np.testing.assert_allclose(computed, ref, atol=1e-11, rtol=0)
    return dict(
        reference_controls=controls,
        reference_max_error=float(np.max(np.abs(np.array(computed) - ref))),
        p_second_if_first_zero=ref[1] / (ref[0] + ref[1])
        if ref[0] + ref[1] > 0
        else None,
        p_second_if_first_one=p11 / m[0] if m[0] > 0 else None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    args = parser.parse_args()
    q, moments = load_circuit(args.source)
    rows = [
        dict(wire_ids=ids, **run(moments, [q[i] for i in ids], depth))
        for depth, ids in [
            (16, [28, 29]),
            (43, [28, 29]),
            (44, [28, 29]),
            (46, [28, 29]),
            (48, [28, 29]),
            (43, [27, 52]),
            (58, [50, 52]),
            (81, [50, 52]),
        ]
    ]
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(
        json.dumps(
            dict(
                source_sha256=DIGEST,
                tensor_limit=CAP,
                work_limit=WORK,
                process_peak_rss_bytes=rss if sys.platform == "darwin" else rss * 1024,
                rows=rows,
            ),
            indent=2,
            allow_nan=False,
        )
    )
