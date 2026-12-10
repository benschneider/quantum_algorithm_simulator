"""Check fusion on held-out dense circuits with arbitrary complex two-wire gates."""

import argparse
import json
from statistics import median
from time import perf_counter

import cotengra as ct
import numpy as np

from pair_fusion import fuse_pairs, refine_for_writes


def control(topology, width=18):
    rng = np.random.default_rng(2483)
    labels = tuple(range(width))
    inputs = [labels]
    state = rng.normal(size=(2,) * width) + 1j * rng.normal(size=(2,) * width)
    state /= np.linalg.norm(state)
    arrays = [state]
    sites = list(labels)
    reference = state
    for step in range(24):
        if topology == "chain":
            a, b = step % width, (step + 1) % width
        else:
            a, b = rng.choice(width, size=2, replace=False)
        m = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        gate = np.linalg.qr(m)[0]
        before = np.moveaxis(reference, [a, b], [0, 1])
        after = (gate @ before.reshape(4, -1)).reshape(before.shape)
        reference = np.moveaxis(after, [0, 1], [a, b])
        u, v = width + 2 * step, width + 2 * step + 1
        inputs.append((u, v, sites[a], sites[b]))
        sites[a], sites[b] = u, v
        arrays.append(gate.reshape(2, 2, 2, 2))
    path = [(0, 1)] + [(len(inputs) + i - 1, i + 1) for i in range(1, len(inputs) - 1)]
    inputs = [tuple(map(ct.get_symbol, row)) for row in inputs]
    sites = tuple(map(ct.get_symbol, sites))
    original = ct.ContractionTree.from_path(
        inputs, tuple(sites), {i: 2 for row in inputs for i in row}, ssa_path=path
    )
    start = perf_counter()
    fused, n = fuse_pairs(original, 4 << 20)
    fusion_s = perf_counter() - start
    start = perf_counter()
    weighted = refine_for_writes(original, 64)
    search_s = perf_counter() - start
    results = {}
    for name, plan, planning in [
        ("original", original, 0),
        ("fused", fused, fusion_s),
        ("traffic", weighted, search_s),
    ]:
        if 16 * plan.peak_size() > 64 << 20:
            results[name] = dict(status="declined")
            continue
        timings = []
        for _ in range(3):
            start = perf_counter()
            value = plan.contract(arrays)
            timings.append(perf_counter() - start)
            error = float(np.max(abs(reference - value)))
            assert error < 1e-13
        results[name] = dict(
            planning_s=planning, median_s=median(timings), max_amplitude_error=error
        )
    return dict(wires=width, gates=len(inputs) - 1, fused_pairs=n, **results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", choices=("chain", "random"))
    args = parser.parse_args()
    print(json.dumps(control(args.topology)))
