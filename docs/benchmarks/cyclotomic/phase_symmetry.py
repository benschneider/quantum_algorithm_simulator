"""Find translations of path bits that preserve the phase up to a sign."""

from collections import defaultdict


def set_bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def symmetries(groups, free):
    # For an eighth phase, require its path parity to stay fixed. A sign
    # (-1)^(a*b) allows more: its change under x -> x+v is the Boolean
    # derivative (a.v)*b + (b.v)*a + (a.v)*(b.v). Its coefficients of x
    # must vanish. Its constant part may still depend on the requested output.
    equations = set()
    polar = defaultdict(int)
    signs = []
    for terms in groups.values():
        for k, a, b in terms:
            if k != 4:
                equations.add(a[0])
                continue
            signs.append((a, b))
            if b is not None:
                for bit in set_bits(a[0]):
                    polar[bit] ^= b[0]
                for bit in set_bits(b[0]):
                    polar[bit] ^= a[0]

    pivots = {}
    for row in sorted(equations | set(polar.values())):
        while row:
            bit = 1 << (row.bit_length() - 1)
            if bit not in pivots:
                pivots[bit] = row ^ bit
                break
            row ^= pivots[bit] | bit

    # Each vector gets one distinct unconstrained coordinate. Setting those
    # coordinates to zero picks one representative per translation orbit.
    basis = {bit: bit for bit in set_bits(free ^ sum(pivots))}
    for bit, rest in sorted(pivots.items()):
        for coord, v in basis.items():
            if (v & rest).bit_count() % 2:
                basis[coord] |= bit

    tests = []
    for v in basis.values():
        output_mask = constant = 0
        for a, b in signs:
            da = (a[0] & v).bit_count() % 2
            if b is None:
                constant ^= da
            else:
                db = (b[0] & v).bit_count() % 2
                if da:
                    output_mask ^= b[1]
                if db:
                    output_mask ^= a[1]
                constant ^= da & db
        if output_mask or constant:
            tests.append((output_mask, constant))

    keep = sum(pivots)
    reduced = defaultdict(list)
    for terms in groups.values():
        for k, a, b in terms:
            first = a[0] & keep, a[1]
            second = None if b is None else (b[0] & keep, b[1])
            if first != (0, 0) and second != (0, 0):
                reduced[first[0] | (second[0] if second else 0)].append(
                    (k, first, second)
                )
    return reduced, keep, tests
