"""Independent complex tensor contraction with PyTorch autograd for a local QAOA term."""

from collections import Counter
import csv
import math
import random
import sys
import torch
from sweep import cones, dense, graph, np

torch.set_num_threads(1)
torch.set_default_dtype(torch.float64)
Z = torch.diag(torch.tensor([1.0, -1.0])).to(torch.complex128)
IDENTITY = torch.eye(2, dtype=torch.complex128)
X = IDENTITY.flip([0])
ZZ = torch.tensor([[1.0, -1.0], [-1.0, 1.0]])


def tensors(n, layers, params):
    # Forward indexing by wire and number of elapsed mixers. For each
    # unmeasured wire identify its final pair of indices in the trace.
    # On measured wires absorb the last rotation into the observable.
    last = [sum(i < size for _, size in layers) - int(i < 2) for i in range(n)]
    at = [0] * n
    stride = 2 * len(layers) + 2

    def index(w, bra):
        return stride * w + 2 * at[w] + (bra and (w < 2 or at[w] != last[w]))

    factors = []
    for layer, (edges, size) in enumerate(layers):
        gamma, beta = params[2 * layer : 2 * layer + 2]
        phase = torch.exp(0.5j * gamma * ZZ)
        mixer = torch.cos(beta) * IDENTITY - 1j * torch.sin(beta) * X
        for u, v in edges:
            for bra in (0, 1):
                factors.append(
                    ((index(u, bra), index(v, bra)), phase.conj() if bra else phase)
                )
        for w in range(size):
            if w < 2 and layer == len(layers) - 1:
                factors.append(((index(w, 0), index(w, 1)), (mixer.mH @ Z @ mixer).T))
            else:
                prev = index(w, 0), index(w, 1)
                at[w] += 1
                for bra in (0, 1):
                    factors.append(
                        ((prev[bra], index(w, bra)), mixer.conj() if bra else mixer)
                    )
    return factors


def order(scopes, seed):
    adj = {}
    for scope in scopes:
        for i in scope:
            adj.setdefault(i, set()).update(j for j in scope if i != j)
    rng = random.Random(seed)
    priorities = {i: rng.random() for i in adj}

    def score(i):
        ns = adj[i]
        d = len(ns)
        fill = sum(len(ns - adj[j]) - 1 for j in ns)
        return (fill, d, priorities[i]) if seed % 2 else (d, fill, priorities[i])

    scores = {i: score(i) for i in adj}
    result = []
    cost = 0
    while adj:
        v = min(scores, key=scores.get)
        ns = adj.pop(v)
        del scores[v]
        cost += 2 ** len(ns)
        update = set(ns)
        for i in ns:
            adj[i].remove(v)
            adj[i].update(ns - {i})
            update.update(adj[i])
        for i in update:
            scores[i] = score(i)
        result.append(v)
    return cost, result


def contractions(factors):
    scopes = [s for s, _ in factors]
    # Plan independently with different factorization and variable numbering.
    ranked = Counter(i for s in scopes for i in s).most_common()
    sliced = []
    while True:
        local = [tuple(i for i in s if i not in sliced) for s in scopes]
        best = order(local, 1)
        if best[0] > 2**17:
            for seed in range(2, 5):
                best = min(best, order(local, seed))
        if best[0] <= 2**20:
            return sliced, best[1]
        sliced.append(ranked[len(sliced)][0])
        if len(sliced) > 8:
            return adaptive(factors)


def adaptive(factors):
    scopes = [set(s) for s, _ in factors]
    fixed = []
    for _ in range(9):
        rest = [s - set(fixed) for s in scopes]
        cost, schedule = min(order(rest, i) for i in range(8))
        if cost <= 2**20:
            return fixed, schedule
        scores = Counter()
        for v in schedule:
            union = set().union(*(s for s in rest if v in s)) - {v}
            rest = [s for s in rest if v not in s] + [union]
            for x in union:
                scores[x] += 2 ** len(union)
        fixed.append(scores.most_common(1)[0][0])
    raise ValueError("too wide")


def contract(factors, order, fixed):
    fs = []
    for scope, t in factors:
        idx = tuple(fixed.get(i, slice(None)) for i in scope)
        fs.append((tuple(i for i in scope if i not in fixed), t[idx]))
    for v in order:
        picked = [(s, t) for s, t in fs if v in s]
        fs = [(s, t) for s, t in fs if v not in s]
        union = sorted({i for s, _ in picked for i in s})
        args = []
        for s, t in picked:
            args.extend([t, [union.index(i) for i in s]])
        dest = tuple(i for i in union if i != v)
        args.append([union.index(i) for i in dest])
        fs.append((dest, torch.einsum(*args)))
    return math.prod(t for s, t in fs)


def evaluate(key, point):
    n, layers = key
    params = torch.tensor(point, requires_grad=True)
    fixed, order = contractions(tensors(n, layers, params))
    result = 0.5
    for assignment in range(2 ** len(fixed)):
        bits = {v: (assignment >> j) & 1 for j, v in enumerate(fixed)}
        x = -(0.5 ** (n + 1)) * contract(tensors(n, layers, params), order, bits).real
        result += x.item()
        x.backward()
    return np.array([result, *params.grad.tolist()])


def main(n, p, seed=311, binding=0):
    edges = graph(n, True, seed)
    keys = Counter(cones(n, edges, p))
    from network_sweep import points

    point = points(p)[binding]
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["id", "count", "wires", "cut"] + [f"g{i}" for i in range(2 * p)])
    for i, (key, count) in enumerate(keys.items()):
        vals = evaluate(key, point)
        assert np.isfinite(vals).all()
        if key[0] <= 14:
            assert np.max(np.abs(vals - dense(*key, [(0, 1)], point))) < 1e-12
        out.writerow([i, count, key[0], *vals])
        sys.stdout.flush()


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
