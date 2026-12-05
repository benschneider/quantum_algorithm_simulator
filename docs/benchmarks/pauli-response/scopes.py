"""Independent GF(2) profile of the rotation weights in the MaxCut cones."""

from torch_reference import order


def system(program):
    n = int(program[0])

    # After commuting through the initial H layer, Z phases become X
    # rotations and mixers become Z rotations. Phase signs are tracked
    # in the native solver. Here measure only the weight dependencies.
    def label(tokens):
        x = z = 0
        for op in tokens:
            bit = 1 << int(op[1:])
            if op[0] == "Z":
                x ^= bit
            else:
                assert op[0] == "X"
                z ^= bit
        return x, z

    labels = [label(program[1].split())]
    anti = [0]
    for line in reversed(program[2 + n :]):
        x, z = label(line.split()[3:])
        a = sum(
            (((x & w) ^ (z & v)).bit_count() % 2) << k
            for k, (v, w) in enumerate(labels)
        )
        assert a
        labels.append((x, z))
        anti.append(a)
    rows = {}
    for i in range(n):
        r = sum(((x >> i) & 1) << k for k, (x, z) in enumerate(labels))
        while r:
            j = r.bit_length() - 1
            if j not in rows:
                rows[j] = r
                break
            r ^= rows[j]
    assert 0 not in rows

    def solve(k):
        v = 1 << k
        for j in sorted(rows):
            v |= ((rows[j] & v).bit_count() % 2) << j
        return v

    free = [j for j in range(1, len(labels)) if j not in rows]
    basis = [solve(j) for j in free]
    local = basis.copy()
    prev = {}
    for i, j in enumerate(free):
        x, z = labels[j]
        comm = sum(
            (((x & w) ^ (z & v)).bit_count() % 2) << k
            for k, (v, w) in enumerate(labels)
        )
        key = (basis[i] ^ (1 << j), comm)
        if key in prev:
            local[prev[key]] ^= basis[i]
        prev[key] = i

    return solve(0), basis, local, anti


def profile(program):
    _, basis, local, anti = system(program)

    def scopes(b):
        return [
            tuple(
                i
                for i, v in enumerate(b)
                if v >> j & 1 or (v & anti[j]).bit_count() % 2
            )
            for j in range(1, len(anti))
        ]

    s = scopes(local)
    best, route = min(order(s, k) for k in range(8))

    def peak(route):
        fs = list(map(set, s))
        w = 0
        for v in route:
            b = set().union(*(f for f in fs if v in f))
            w = max(w, len(b))
            fs = [f for f in fs if v not in f] + [b - {v}]
        return w

    return [
        max(map(len, scopes(basis))),
        max(map(len, s)),
        peak(range(len(local))),
        peak(route),
        best,
    ]
