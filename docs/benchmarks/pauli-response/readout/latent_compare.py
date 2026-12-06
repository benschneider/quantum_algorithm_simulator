"""Compare independent XOR factors via a common partition in reference coordinates."""

import numpy as np


def bits(mask):
    while mask:
        k = mask & -mask
        yield k.bit_length() - 1
        mask ^= k


def combine(rows, mask):
    x = 0
    for k in bits(mask):
        x ^= rows[k]
    return x


def dual(columns, n):
    """Dual parity masks for an invertible square binary map."""
    if len(columns) != n or any(x < 0 or x >= 1 << n for x in columns):
        raise ValueError("expected a square output map")
    rows = [
        sum(((x >> j) & 1) << i for i, x in enumerate(columns)) | (1 << (n + j))
        for j in range(n)
    ]
    for i in range(n):
        p = next((j for j in range(i, n) if rows[j] >> i & 1), None)
        if p is None:
            raise ValueError("singular reference map")
        rows[p], rows[i] = rows[i], rows[p]
        for j in range(n):
            if j != i and rows[j] >> i & 1:
                rows[j] ^= rows[i]
    return [v >> n for v in rows]


def project(x, masks):
    return sum(((x & m).bit_count() % 2) << j for j, m in enumerate(masks))


def walsh(table):
    a = np.array(table, dtype=float)
    step = 1
    while step < len(a):
        block = a.reshape(-1, 2 * step)
        x, y = block[:, :step].copy(), block[:, step:].copy()
        block[:, :step] = x + y
        block[:, step:] = x - y
        step *= 2
    return a


def compare(n, before, after, max_bits=12):
    """One point per plan. Return scores, best local witness and common regions.

    The candidate map may have a kernel. Reference coordinates must span
    the physical space bijectively. Inputs are trusted worker outputs.
    Scores are largest local Fourier residuals against independence with
    the original marginal. Witness is a physical parity mask and its two means.
    """
    masks = dual(sum(before[1], []), n)
    owner = [i for i, b in enumerate(before[1]) for _ in b]
    parent = list(range(len(before[1])))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    programs = []
    for offset, basis, (tables,) in (before, after):
        factors = []
        for b, t in zip(basis, tables, strict=True):
            cols = [project(x, masks) for x in b]
            touched = {owner[j] for x in cols for j in bits(x)}
            if touched:
                k = min(touched)
                for i in touched:
                    parent[root(i)] = root(k)
                factors.append((k, cols, walsh(t)))
        programs.append((project(offset, masks), factors))
    regions = {}
    for j, k in enumerate(owner):
        regions.setdefault(root(k), []).append(j)
    if any(len(v) > max_bits for v in regions.values()):
        raise ValueError("common region exceeds comparison budget")
    scores = np.zeros(len(parent))
    witness = (0, 1.0, 1.0)
    groups = []
    for k, indices in regions.items():
        local = [1 << j for j in indices]
        families = {owner[j] for j in indices}
        groups.append(families)
        s = np.arange(1 << len(indices))

        def dot(v):
            return (np.bitwise_count(s & project(v, local)) & 1).astype(int)

        def moments(program):
            offset, factors = program
            v = 1.0 - 2.0 * dot(offset)
            for i, cols, m in factors:
                if root(i) == k:
                    v *= m[sum(dot(x) << j for j, x in enumerate(cols))]
            return v

        a, b = map(moments, programs)
        for i in families:
            u = sum(1 << h for h, j in enumerate(indices) if owner[j] == i)
            scores[i] = np.max(abs(b - a[s & u] * b[s & ~u]))
        best = int(np.argmax(abs(b - a)))
        if abs(b[best] - a[best]) > abs(witness[2] - witness[1]):
            witness = (combine([masks[j] for j in indices], best), a[best], b[best])
    return scores, witness, groups


def factor_axes(n, basis):
    axes = dual(sum(basis, []), n)
    start = 0
    for b in basis:
        yield axes[start : start + len(b)]
        start += len(b)


def mean_program(plan):
    offset, basis, (tables,) = plan
    factors = [(b, walsh(t)) for b, t in zip(basis, tables, strict=True)]

    def evaluate(mask):
        v = 1.0 - 2.0 * ((mask & offset).bit_count() % 2)
        for b, t in factors:
            v *= t[project(mask, b)]
        return v

    return evaluate


def entropy(moments):
    prob = walsh(moments) / len(moments)
    assert abs(prob.sum() - 1) < 1e-10 and prob.min() > -1e-10
    p = prob[prob > 0]
    return -p @ np.log(p)


def two_sided(n, before, after):
    """Find a separating parity in either product basis, using square maps.

    Returns the best tested witness, per-side maximum gaps, the number of
    unique probes, and a numerical estimate of the entropy-based TV bound.
    No tolerance-based equality certificate is implied.
    """
    a, b = mean_program(before), mean_program(after)
    values = {0: (1.0, 1.0)}
    best = (0, 1.0, 1.0)
    sides = []
    increment = 0.0
    for side, plan in enumerate((before, after)):
        gap = 0.0
        for axes in factor_axes(n, plan[1]):
            means = []
            for k in range(1 << len(axes)):
                m = combine(axes, k)
                if m not in values:
                    values[m] = a(m), b(m)
                x, y = values[m]
                means.append((x, y))
                gap = max(gap, abs(x - y))
                if abs(y - x) > abs(best[1] - best[2]):
                    best = m, x, y
            t = np.array(means)
            increment += entropy(t.mean(axis=1)) - entropy(t[:, side])
        sides.append(gap)
    return best, sides, len(values) - 1, min(1.0, np.sqrt(max(0.0, increment)))
