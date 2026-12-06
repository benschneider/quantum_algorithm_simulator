"""Full branch sum on physical bridge ports, independent of native residual bits."""

from itertools import product, combinations
import numpy as np
from factor_panel import circuit, QuantumState, reference


def design(panel):
    if panel == "retry":
        sizes = [(32, 8), (40, 8), (48, 8)]
        seeds = [1451, 1452, 1471, 1472]
        shapes = ["ladder", "ring"]
    elif panel == "introduce":
        sizes = [(32, 8), (48, 8)]
        seeds = [1491, 1492, 1493]
        shapes = ["ladder", "ring", "chorded", "random10"]
    elif panel == "limits":
        sizes = [(32, 8), (40, 8), (48, 8)]
        seeds = [1471, 1472]
        shapes = ["ladder", "ring", "tree", "clique"]
    elif panel == "screen":
        sizes = [(18, 6), (24, 6), (40, 8)]
        seeds = [1431, 1432]
        shapes = ["chain", "ring", "tree", "clique", "matching"]
    else:
        sizes = [(15, 5), (28, 7), (32, 8), (48, 8)]
        seeds = [1451, 1452]
        shapes = ["chain", "ring", "tree", "ladder", "star", "matching"]
    for (w, p), shape, s, n in product(
        sizes,
        shapes,
        seeds,
        [16384 if panel in ("limits", "retry", "introduce") else 4096, 65536],
    ):
        yield (w, p), shape, s, min(1 << w, n)


def edges(parts, seed, shape):
    rng = np.random.default_rng(seed + 61)
    order = rng.permutation(parts)
    pairs = [(i, i + 1) for i in range(parts - 1)]
    if shape == "ring":
        pairs.append((parts - 1, 0))
    if shape == "chorded":
        pairs.extend([(parts - 1, 0), (0, parts // 2), (1, parts // 2 + 1)])
    if shape == "random10":
        candidates = list(combinations(range(parts), 2))
        pairs = [candidates[i] for i in rng.choice(len(candidates), 10, replace=False)]
    if shape == "tree":
        pairs = [(int(rng.integers(i)), i) for i in range(1, parts)]
    if shape == "star":
        pairs = [(0, i) for i in range(1, parts)]
    if shape == "clique":
        pairs = list(combinations(range(parts), 2))
    if shape == "ladder":
        pairs = [(i, i + 2) for i in range(parts - 2)] + [
            (i, i + 1) for i in range(0, parts - 1, 2)
        ]
    if shape == "matching":
        pairs = pairs[::2]
    return [
        (int(order[i]), int(order[j]), float(np.float32(rng.uniform(-0.93, 0.93))))
        for i, j in pairs
    ]


def general(w, parts, shape, seed, n):
    size = w // parts
    gates = circuit(w, parts, seed, "before")
    split = next(
        i for i, (_, qs, _) in enumerate(gates) if len(set(x // size for x in qs)) > 1
    )
    links = edges(parts, seed, shape)
    local = gates[:split]
    turns = gates[split + parts - 1 : split + 3 * parts - 1]
    scramble = gates[split + 3 * parts - 1 :]
    gates = (
        local
        + [("CZPow", [i * size, j * size], p) for i, j, p in links]
        + turns
        + scramble
    )
    # Local Ry commutes with the links and all H gates on the ports.
    assert [q for _, q, _ in turns[::2]] == [[i * size] for i in range(parts)]
    states = [QuantumState(size) for _ in range(parts)]
    for g, qs, p in local + turns[1::2]:
        reference((g, [q % size for q in qs], p)).update_quantum_state(
            states[qs[0] // size]
        )
    weights = np.ones(1 << parts, complex)
    for m in range(len(weights)):
        for i, j, p in links:
            if (m >> i) & (m >> j) & 1:
                weights[m] *= np.exp(1j * np.pi * p)
    rng = np.random.default_rng(seed + 971)
    addr = rng.choice(1 << w, n, replace=False).astype(np.uint64)
    # Split the ports into two halves. Each side forms a vector over
    # its assignments. The matrix between them contains all link phases.
    mid = parts // 2
    values = np.empty(n, complex)
    for pos in range(0, n, 2048):
        x = addr[pos : pos + 2048]

        def half(start, end):
            u = np.ones((1, len(x)), complex)
            for i in range(start, end):
                idx = ((x >> (i * size)) & ((1 << size) - 1)).astype(np.int64)
                vec = states[i].get_vector()
                a = vec[idx & ~1]
                b = vec[idx | 1] * (1 - 2 * (idx & 1))
                u = np.concatenate((u * a, u * b), axis=0)
            return u

        left = half(0, mid)
        right = half(mid, parts)
        values[pos : pos + len(x)] = np.sum(
            (weights.reshape(-1, 1 << mid) @ left) * right, axis=0
        ) * (2.0 ** (-parts / 2))
    for g, (a, b), p in scramble:
        if g == "CX":
            addr ^= ((addr >> a) & 1) << b
        else:
            values[((addr >> a) & (addr >> b) & 1) != 0] *= np.exp(1j * np.pi * p)
    if w <= 18:
        q = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(q)
        assert np.max(abs(q.get_vector()[addr] - values)) < 1e-13
    return gates, addr, values
