"""Boolean support, before exact cancellations, of rotation weight tables."""

import numpy as np
from scopes import system, order

FIELDS = "joint_bits live_at_peak joint_live_max output_live_max dense_output_sum live_output_sum joint_live_sum".split()


def factors(program):
    base, _, local, anti = system(program)
    fs = []
    for j, a in enumerate(anti[1:], 1):
        vs = [i for i, v in enumerate(local) if (v >> j) & 1 or (a & v).bit_count() % 2]

        def fill(v, k):
            if k == len(vs):
                return not (v >> j) & 1 or bool((v & a).bit_count() % 2)
            return [fill(v, k + 1), fill(v ^ local[vs[k]], k + 1)]

        fs.append((tuple(vs), np.array(fill(base, 0), dtype=bool)))
    return fs


def profile(program):
    fs = factors(program)
    scopes = [s for s, _ in fs]
    expected, route = min(order(scopes, k) for k in range(8))
    peak = (0, 0)
    joint_max = out_max = dense = live = joint = 0
    for i in route:
        selected = [(s, t) for s, t in fs if i in s]
        fs = [(s, t) for s, t in fs if i not in s]
        vs = sorted(set().union(*(s for s, t in selected)))
        assert len(vs) <= 25
        x = np.ones((2,) * len(vs), bool)
        for s, t in selected:
            x &= t.reshape([2 if k in s else 1 for k in vs])
        count = np.count_nonzero(x)
        peak = max(peak, (len(vs), count))
        joint_max = max(joint_max, count)
        joint += count
        y = x.any(axis=vs.index(i))
        vs.remove(i)
        fs.append((tuple(vs), y))
        count = np.count_nonzero(y)
        live += count
        out_max = max(out_max, count)
        dense += y.size
    assert dense == expected
    assert all(bool(t) for s, t in fs)
    return [*peak, joint_max, out_max, dense, live, joint]
