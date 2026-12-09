"""Estimate the value per stored complex coefficient of raising each MPS bond."""
import math
import time

import numpy as np

from strip_mps import StripMPS


def tensor_bytes(dims, ranks):
    bounds = (1, *ranks, 1)
    return 16 * sum(dim * left * right for dim, left, right in zip(dims, bounds, bounds[1:]))


def feasible_ranks(dims, cap):
    return [min(cap, math.prod(dims[:i]), math.prod(dims[i:])) for i in range(1, len(dims))]


def allocate(dims, base, weights):
    limits = feasible_ranks(dims, 2 * base)
    budget = tensor_bytes(dims, feasible_ranks(dims, base))
    ranks = feasible_ranks(dims, max(1, base // 2))
    used = tensor_bytes(dims, ranks)
    while True:
        best = None
        best_gain = 0.
        bounds = [1, *ranks, 1]
        for i, k in enumerate(ranks):
            if k >= limits[i]:
                continue
            price = 16 * (dims[i] * bounds[i] + dims[i + 1] * bounds[i + 2])
            gain = weights[i][k] / price
            if used + price <= budget and gain > best_gain:
                best, best_gain = (i, price), gain
        if best is None:
            break
        i, price = best
        ranks[i] += 1
        used += price
    assert used == tensor_bytes(dims, ranks) <= budget
    return ranks, budget


def pilot_plan(groups, moments, base):
    start = time.perf_counter()
    dims = [1 << len(group) for group in groups]
    weights = [np.zeros(n) for n in feasible_ranks(dims, 2 * base)]

    def record(i, singular_values):
        n = min(len(weights[i]), len(singular_values))
        weights[i][:n] += singular_values[:n] ** 2

    pilot_cap = max(1, base // 2)
    pilot = StripMPS(groups, pilot_cap, observe_spectrum=record)
    pilot.evolve(moments)
    ranks, budget = allocate(dims, base, weights)
    return dict(pilot_cap=pilot_cap, ranks=ranks, uniform_payload_budget=budget,
                planned_payload_bytes=tensor_bytes(dims, ranks),
                pilot_seconds=time.perf_counter() - start)
