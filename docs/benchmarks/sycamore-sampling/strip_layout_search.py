"""Find certified strip partitions from the prefix interaction graph alone."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import sys
from time import perf_counter

import cirq
import networkx as nx
import numpy as np

from strip_replay_certificate import certified_bonds, two_wire_rank_bound


@dataclass
class Plan:
    groups: tuple
    bonds: tuple
    payload: int
    work: int


def graph_inputs(wires, moments):
    lookup = {q: i for i, q in enumerate(wires)}
    graph = nx.Graph()
    graph.add_nodes_from(range(len(wires)))
    touches = [0] * len(wires)
    for moment in moments:
        for op in moment:
            if not 1 <= len(op.qubits) <= 2 or any(
                q not in lookup or q.dimension != 2 for q in op.qubits
            ):
                return None
            u = cirq.unitary(op, default=None)
            if u is None:
                return None
            sites = [lookup[q] for q in op.qubits]
            for i in sites:
                touches[i] += 1
            if len(sites) == 2:
                a, b = sites
                if not graph.has_edge(a, b):
                    graph.add_edge(a, b, weight=0.0, gates=0, rank=1)
                edge = graph[a][b]
                factor = int(two_wire_rank_bound(u))
                edge["weight"] += max(1.0, np.log2(factor))
                edge["rank"] *= factor
                edge["gates"] += 1
    return graph, touches


def orders(graph):
    """Sweep graph distances and low Laplacian modes, independent of coordinates."""
    components = sorted(
        (sorted(c) for c in nx.connected_components(graph)), key=lambda c: c[0]
    )
    families = []
    for component in components:
        g = graph.subgraph(component)
        if len(g) == 1:
            families.append([component])
            continue
        a = nx.to_numpy_array(g, nodelist=component)
        _, v = np.linalg.eigh(np.diag(a.sum(axis=1)) - a)
        modes = [dict(zip(component, column, strict=True)) for column in v[:, 1:5].T]
        raw = [sorted(g, key=lambda i: (m[i], i)) for m in modes]
        for seed in component:
            dist = nx.single_source_shortest_path_length(g, seed)
            raw.append(sorted(g, key=lambda i: (dist[i], modes[0][i], i)))
        families.append(raw)
    # Process disconnected components consecutively, so the joins cost rank one.
    # Combining independent families positionally bounds the number of orders.
    for j in range(max(map(len, families))):
        yield tuple(v for family in families for v in family[j % len(family)])


def search(wires, moments, cap=32, max_site=8, tensor_bytes=64 << 20):
    """Minimize estimated work over graph sweep cuts; None means no certificate found."""
    wires = tuple(wires)
    moments = tuple(moments)
    if (
        cap < 1
        or max_site < 1
        or tensor_bytes < 1
        or not wires
        or len(set(wires)) != len(wires)
    ):
        raise ValueError("invalid layout bounds or wire list")
    inputs = graph_inputs(wires, moments)
    if inputs is None:
        return None
    graph, touches = inputs
    n = len(wires)
    # Store feasible prefix sets, their certified cut rank, and their neighbors.
    cuts = {0: (1, 0, 0)}
    full = (1 << n) - 1
    neighbors = [sum(1 << v for v in graph[i]) for i in range(n)]
    for order in orders(graph):
        mask = boundary = crossings = 0
        rank = 1
        for count, i in enumerate(order, 1):
            for j, edge in graph[i].items():
                if mask >> j & 1:
                    rank //= edge["rank"]
                    crossings -= edge["gates"]
                else:
                    rank *= edge["rank"]
                    crossings += edge["gates"]
            mask |= 1 << i
            boundary |= neighbors[i]
            k = min(rank, 1 << min(count, n - count))
            if k <= cap:
                cuts[mask] = (k, boundary & ~mask, crossings)
    if n <= 10:
        # Complete cut coverage for small controls gives the optimum of the
        # scoring model, including disconnected partitions and idle wires.
        for mask in range(1, full):
            if mask in cuts:
                continue
            rank = 1
            crossings = boundary = 0
            for i in range(n):
                if mask >> i & 1:
                    boundary |= neighbors[i]
                    for j, edge in graph[i].items():
                        if not mask >> j & 1:
                            rank *= edge["rank"]
                            crossings += edge["gates"]
            count = mask.bit_count()
            rank = min(rank, 1 << min(count, n - count))
            if rank <= cap:
                cuts[mask] = (rank, boundary & ~mask, crossings)
    by_size = [[] for _ in range(n + 1)]
    for mask in cuts:
        by_size[mask.bit_count()].append(mask)
    # Pareto labels preserve lower-storage paths when the fastest partial path
    # could exceed the byte budget after adding the remaining sites.
    paths = {0: [(0, 0, None)]}
    for size in range(1, n + 1):
        for b in by_size[size]:
            found = []
            rb, _, cross = cuts[b]
            for size_a in range(max(0, size - max_site), size):
                width = size - size_a
                for a in by_size[size_a]:
                    if a not in paths or (a | cuts[a][1]) & ~b:
                        continue
                    site = b ^ a
                    left = cuts[a][0]
                    entries = left * (1 << width) * rb
                    incidence = sum(touches[i] for i in range(n) if site >> i & 1)
                    # Each crossing first QR-factors both affected site tensors.
                    # A reduced QR with width O(rank) costs O(entries * rank).
                    # Charge it on each side and charge the small SVD once.
                    qr_work = entries * (cuts[a][2] * left + cross * rb)
                    extra = (
                        entries * (1 + incidence) + 2 * qr_work + cross * (4 * rb) ** 3
                    )
                    for prev_work, prev_bytes, trail in paths[a]:
                        need = prev_bytes + 16 * entries
                        if need <= tensor_bytes:
                            found.append((prev_work + extra, need, (site, trail)))
            if found:
                frontier = []
                lowest = tensor_bytes + 1
                for work, need, trail in sorted(found, key=lambda t: (t[0], t[1])):
                    if need < lowest:
                        frontier.append((work, need, trail))
                        lowest = need
                paths[b] = frontier
    if full not in paths:
        return None
    work, payload, trail = paths[full][0]
    groups = []
    while trail:
        site, trail = trail
        groups.append(tuple(q for i, q in enumerate(wires) if site >> i & 1))
    groups = tuple(reversed(groups))
    bounds = certified_bonds(groups, moments, cap)
    if bounds is None:
        raise AssertionError("rank or topology disagreement")
    return Plan(groups, tuple(bounds), payload, work)


def grid_case(bridges, edit, seed):
    wires = cirq.LineQubit.range(40)
    rng = np.random.default_rng(seed)
    labels = wires if seed == 0 else [wires[i] for i in rng.permutation(40)]
    rows = [tuple(labels[8 * r : 8 * r + 8]) for r in range(5)]
    columns = [tuple(labels[c::8]) for c in range(8)]
    circuit = cirq.Circuit(cirq.Moment(cirq.H(q) for q in labels))
    theta = np.sqrt(np.arange(1, 41)) / 7
    if edit == "phase":
        theta[7] += 0.1683
    circuit.append(
        cirq.Moment(
            cirq.ZPowGate(exponent=t / np.pi)(q)
            for q, t in zip(labels, theta, strict=True)
        )
    )
    edges = [(i, i + 1) for i in range(40) if i % 8 != 7] + [
        (8 * r + c, 8 * (r + 1) + c)
        for r in range(4)
        for c in [(3 * j + r) % 8 for j in range(bridges)]
    ]
    gates = []
    for a, b in edges:
        g = (
            cirq.FSimGate(theta=0.29, phi=0.12)
            if edit == "fsim" and a == 19 and b == 20
            else cirq.CZ
        )
        gates.append(g.on(labels[a], labels[b]))
    if edit == "rewire":
        gates.pop(0)
        gates.append(cirq.CZ(labels[0], labels[7]))
    if edit == "chord":
        gates.append(cirq.CZ(labels[0], labels[39]))
    circuit += cirq.Circuit(gates)
    circuit.append(cirq.H(labels[19]), strategy=cirq.InsertStrategy.NEW)
    return labels, circuit, rows, columns


def address_reference(circuit, wires, addresses):
    """Undo each gate on selected output bras down to the uniform product input."""
    # A few mixing gates keep these fixtures sparse when traversed backward.
    ops = list(circuit.all_operations())
    first = list(circuit[0].operations)
    if len(first) != len(wires) or any(op.gate != cirq.H for op in first):
        raise ValueError("reference needs full H preparation")
    result = []
    for chunk in np.array_split(addresses, 8):
        labels = np.array(chunk, dtype=np.uint64)
        which = np.arange(len(labels))
        coeff = np.ones(len(labels), complex)
        for op in reversed(ops[len(first) :]):
            shifts = [wires.index(q) for q in op.qubits]
            bits = 0
            mask = 0
            for i in shifts:
                bits = 2 * bits + ((labels >> i) & 1)
                mask |= 1 << i
            base = labels & np.uint64(((1 << len(wires)) - 1) ^ mask)
            matrix = cirq.unitary(op)
            new = []
            for col in range(len(matrix)):
                data = matrix[bits, col]
                keep = data != 0
                if keep.any():
                    encoded = sum(
                        ((col >> (len(shifts) - 1 - k)) & 1) << i
                        for k, i in enumerate(shifts)
                    )
                    new.append(
                        (
                            base[keep] | np.uint64(encoded),
                            which[keep],
                            coeff[keep] * data[keep],
                        )
                    )
            labels, which, coeff = (
                np.concatenate(part) for part in zip(*new, strict=True)
            )
        answer = np.zeros(len(chunk), complex)
        np.add.at(answer, which, coeff)
        result.append(answer * 2.0 ** (-len(wires) / 2))
    return np.concatenate(result)


def grid_run(bridges, edit, seed):
    from hardware_label_readout import amplitudes
    from strip_full import peak_rss
    from strip_mps import StripMPS

    labels, circuit, rows, cols = grid_case(bridges, edit, seed)
    wires = sorted(labels)
    start = perf_counter()
    picked = search(wires, circuit)
    plan_seconds = perf_counter() - start
    rng = np.random.default_rng(404)
    x = rng.integers(0, 1 << 40, 256, dtype=np.uint64)
    ref = address_reference(circuit, labels, x)
    runs = {}
    for name, groups in [
        ("row oracle", rows),
        ("column oracle", cols),
        ("inferred", picked.groups if picked else None),
    ]:
        bonds = None if groups is None else certified_bonds(groups, circuit, 32)
        if bonds is None:
            runs[name] = None
            continue
        tick = perf_counter()
        state = StripMPS(groups, 32, bond_caps=bonds)
        state.evolve(circuit, schedule="by-cut")
        seconds = perf_counter() - tick
        observed = amplitudes(state, labels, x, left_is_q0=False)
        err = float(abs(ref - observed).max() * 2.0**20)
        if err > 2e-11 or state.truncations:
            raise ArithmeticError(
                "certified grid disagrees with independent amplitudes"
            )
        runs[name] = dict(
            seconds=seconds,
            retained_bytes=state.storage_bytes,
            max_scaled_error=err,
            max_bond=max(bonds, default=1),
        )
    return dict(
        bridges=bridges,
        edit=edit,
        wire_permutation_seed=seed,
        plan_seconds=plan_seconds,
        routes=runs,
        selected_groups=[[labels.index(q) for q in g] for g in picked.groups]
        if picked
        else None,
        payload_bound_bytes=picked.payload if picked else None,
        peak_rss_bytes=peak_rss(),
    )


def prefix_check(wires, moments, plan):
    from hardware_label_readout import amplitudes
    from strip_mps import StripMPS

    graph, _ = graph_inputs(wires, moments)
    sim = cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
    addresses = np.random.default_rng(412).integers(
        0, 1 << len(wires), size=256, dtype=np.uint64
    )
    ref = np.ones(len(addresses), dtype=np.complex128)
    for component in nx.connected_components(graph):
        idx = sorted(component)
        if len(idx) > 16:
            return None
        group = [wires[i] for i in idx]
        subset = cirq.Circuit(
            cirq.Moment(op for op in m if op.qubits[0] in group) for m in moments
        )
        vector = sim.simulate(subset, qubit_order=group).final_state_vector
        address = np.zeros(len(addresses), dtype=np.uint64)
        for i in idx:
            address = 2 * address + ((addresses >> i) & 1)
        ref *= vector[address]
    state = StripMPS(plan.groups, 32, bond_caps=plan.bonds)
    state.evolve(moments, schedule="by-cut")
    actual = amplitudes(state, wires, addresses, left_is_q0=False)
    error = float(np.max(abs(actual - ref)) * 2.0 ** (len(wires) / 2))
    if error > 1e-9 or state.truncations:
        raise ArithmeticError("Sycamore component reference mismatch")
    return dict(
        addresses=len(addresses),
        max_scaled_error=error,
        retain_bytes=state.storage_bytes,
    )


def main():
    from depth_reference import load_circuit
    from strip_full import guarded_worker
    from strip_window_full import single_thread_env

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path)
    p.add_argument("--worker", nargs=3, metavar=("BRIDGES", "EDIT", "SEED"))
    args = p.parse_args()
    if args.worker:
        b, e, s = args.worker
        out = grid_run(int(b), e, int(s))
    else:
        rows = []
        for b, e in [
            (1, "base"),
            (3, "phase"),
            (5, "base"),
            (5, "fsim"),
            (3, "rewire"),
            (3, "chord"),
        ]:
            for seed in (0, 311):
                rows.append(
                    guarded_worker(
                        [sys.executable, __file__, "--worker", str(b), e, str(seed)],
                        single_thread_env(),
                    )
                )
        out = dict(
            cap=32,
            max_site=8,
            payload_limit=64 << 20,
            addresses_per_grid=256,
            runs=rows,
        )
        if args.source:
            wires, moments = load_circuit(args.source)
            out["sycamore"] = []
            for depth in (8, 24, 81):
                part = moments[:depth]
                tick = perf_counter()
                plan = search(wires, part)
                out["sycamore"].append(
                    dict(
                        depth=depth,
                        seconds=perf_counter() - tick,
                        inferred=[len(g) for g in plan.groups] if plan else None,
                        bounds=plan.bonds if plan else None,
                        reference=prefix_check(wires, part, plan) if plan else None,
                    )
                )
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
