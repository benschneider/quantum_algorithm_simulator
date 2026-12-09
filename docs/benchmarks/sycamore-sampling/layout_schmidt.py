"""Bound retained squared overlap on a proposed layout of a factored strip state."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from depth_reference import DIGEST, load_circuit
from strip_mps import StripMPS
from strip_width import geometry


def factored_vectors(state, max_factor_wires):
    """Collect rank-one-separated, bounded connected factors in physical wire order."""
    factors = []
    start = 0
    for end, site in enumerate(state.a, start=1):
        if site.shape[-1] != 1:
            continue
        wires = tuple(q for group in state.groups[start:end] for q in group)
        if len(wires) > max_factor_wires:
            return None
        vec = np.ones((1, 1), dtype=np.complex128)
        for tensor in state.a[start:end]:
            vec = (vec @ tensor.reshape(tensor.shape[0], -1)).reshape(-1, tensor.shape[-1])
        factors.append((wires, vec.ravel()))
        start = end
    return factors


def cut_weights(vector, size, subset):
    if not subset or len(subset) == size:
        return np.ones(1)
    rest = [i for i in range(size) if i not in subset]
    matrix = vector.reshape((2,) * size).transpose(*subset, *rest).reshape(2**len(subset), -1)
    s = np.linalg.svd(matrix, compute_uv=False)
    weights = s**2
    return weights / weights.sum()


def top_product_mass(spectra, cap):
    # All weights are nonnegative. A partial product below the top k cannot
    # outrank the k larger partial products multiplied by the same next weight.
    top = np.ones(1)
    for values in spectra:
        if len(values) == 1:
            continue
        top = np.multiply.outer(top, values[:cap]).ravel()
        if len(top) > cap:
            top = np.partition(top, len(top) - cap)[-cap:]
    return min(1., float(top.sum()))


def factor_layout_certificate(state, target, cap, swap_cap=None, *, max_factor_wires=12,
                              include_route=False):
    """Report a sharp single-cut bound for every destination cut and exchange."""
    if swap_cap is None:
        swap_cap = cap
    if min(cap, swap_cap, max_factor_wires) < 1:
        raise ValueError("caps and maximum factor width must be positive")
    source = [q for group in state.groups for q in group]
    desired = [q for group in target for q in group]
    if len(source) != len(desired) or set(source) != set(desired) or not all(target):
        raise ValueError("target must partition all source wires")
    factors = factored_vectors(state, max_factor_wires)
    if factors is None:
        return None
    caches = [{} for _ in factors]

    def bound(wires, rank):
        left = set(wires)
        spectra = []
        for (group, vector), cache in zip(factors, caches, strict=True):
            a = tuple(i for i, q in enumerate(group) if q in left)
            b = tuple(i for i, q in enumerate(group) if q not in left)
            key = min((a, b), key=lambda k: (len(k), k))
            if key:
                if key not in cache:
                    cache[key] = cut_weights(vector, len(group), key)
                spectra.append(cache[key])
        return top_product_mass(spectra, rank)

    destination = []
    prefix = []
    for group in target[:-1]:
        prefix.extend(group)
        destination.append(bound(prefix, cap))

    order = list(source)
    route = []
    weakest_cut = None
    minimum = 1.
    for i, wire in enumerate(desired):
        for j in range(order.index(wire) - 1, i - 1, -1):
            order[j], order[j + 1] = order[j + 1], order[j]
            mass = bound(order[:j + 1], swap_cap)
            route.append(mass)
            if mass < minimum:
                minimum = mass
                weakest_cut = dict(exchange=len(route), left_wire_count=j + 1)
    result = dict(factor_wires=[len(w) for w, _ in factors], destination_cap=cap,
                  destination_cut_masses=destination, weakest_destination_mass=min(destination, default=1.),
                  swap_cap=swap_cap, exchanges=len(route), weakest_exchange_mass=minimum,
                  weakest_exchange=weakest_cut, local_spectra_evaluated=sum(map(len, caches)))
    if include_route:
        result["exchange_cut_masses"] = route
    return result


def overlap_with_factors(factors, state, *, max_intermediate_bytes=256 << 20):
    """Contract the incoming independent factors with the candidate in its strip order."""
    import opt_einsum as oe

    order = [q for group in state.groups for q in group]
    partitions = {q: site for site, group in enumerate(state.groups) for q in group}
    kernels = {}
    residual = 0.
    for i, (wires, vector) in enumerate(factors):
        if len({partitions[q] for q in wires}) != len(wires):
            raise ValueError("validation requires at most one factor wire per target site")
        target = sorted(wires, key=order.index)
        permuted = vector.reshape((2,) * len(wires)).transpose([wires.index(q) for q in target]).ravel()
        exact = permuted / np.linalg.norm(permuted)
        rest = exact
        rebuilt = np.ones((1, 1), dtype=np.complex128)
        for q in target[:-1]:
            left = rebuilt.shape[-1]
            u, singulars, vh = np.linalg.svd(rest.reshape(2*left, -1), full_matrices=False)
            rank = max(1, int(np.count_nonzero(singulars > 1e-14)))
            local = u[:, :rank].reshape(left, 2, rank)
            rest = singulars[:rank, None] * vh[:rank]
            kernels[q] = i, local
            rebuilt = (rebuilt @ local.reshape(left, -1)).reshape(-1, rank)
        local = rest.reshape(rebuilt.shape[1], 2, 1)
        kernels[target[-1]] = i, local
        rebuilt = (rebuilt @ local.reshape(rebuilt.shape[1], 2)).ravel()
        residual += float(np.linalg.norm(rebuilt-exact))
    if residual > 1e-12:
        raise ArithmeticError("factor reconstruction residual too large")

    n = len(factors)
    frontier = np.ones((1,) * (n + 1), dtype=np.complex128)
    largest = 0
    for group, site in zip(state.groups, state.a, strict=True):
        d = len(group)
        legs = list(range(n))
        bits = list(range(n + 1, n + 1 + d))
        next_site = 2*n + 1 + d
        args = [frontier, [*legs, n], site.reshape(site.shape[0], *(2,) * d, site.shape[-1]).conj(),
                [n, *bits, next_site]]
        for q, bit in zip(group, bits, strict=True):
            i, local = kernels[q]
            out = n + 1 + d + i
            args.extend([local, [legs[i], bit, out]])
            legs[i] = out
        args.append([*legs, next_site])
        path, plan = oe.contract_path(*args, optimize="greedy")
        largest = max(largest, 16 * int(plan.largest_intermediate))
        if largest > max_intermediate_bytes:
            raise MemoryError("overlap contraction exceeds intermediate byte limit")
        frontier = oe.contract(*args, optimize=path)
    return dict(squared_overlap=float(abs(frontier.item())**2), factor_residual_sum=residual,
                largest_intermediate_bytes=largest)


def check(source, columns):
    from strip_moving import regroup
    from strip_width import score
    import cirq

    if columns is None:
        wires, moments = load_circuit(source)
        groups = [sorted((q for q in wires if q.col == c), key=lambda q: q.row)
                  for c in sorted({q.col for q in wires})]
    else:
        _, groups, _, _, moments = geometry(source, columns, "columns")
    state = StripMPS(groups, 128)
    state.evolve(moments[:8], schedule="by-cut")
    wires = [q for group in groups for q in group]
    rows = [sorted((q for q in wires if q.row == r), key=lambda q: q.col)
            for r in sorted({q.row for q in wires})]
    results = []
    for cap in (32, 128):
        start = perf_counter()
        certificate = factor_layout_certificate(state, rows, cap, include_route=True)
        elapsed = perf_counter() - start
        entry = dict(cap=cap, seconds=elapsed, certificate=certificate)
        state.cap = cap
        new, _ = regroup(state, rows, cap)
        entry["factor_validation"] = overlap_with_factors(factored_vectors(state, 12), new)
        if entry["factor_validation"]["squared_overlap"] > certificate["weakest_destination_mass"] + 1e-11:
            raise AssertionError("factor overlap exceeds destination bound")
        if columns is not None:
            order = [q for group in rows for q in group]
            ref = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
                cirq.Circuit(moments[:8]), qubit_order=order).final_state_vector
            observed = score(ref, new.a)["squared_overlap"]
            if observed > certificate["weakest_destination_mass"] + 1e-11:
                raise AssertionError("destination bound violated")
            np.testing.assert_allclose(entry["factor_validation"]["squared_overlap"], observed,
                                       rtol=0, atol=1e-11)
            entry["conversion_squared_overlap_vs_cirq"] = observed
        results.append(entry)
    return dict(qubits=len(wires), checked_moments=8, results=results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    args = p.parse_args()
    results = [check(args.source, n) for n in (3, 5, 6, None)]
    print(json.dumps(dict(source_sha256=DIGEST, runs=results), indent=2, allow_nan=False))
