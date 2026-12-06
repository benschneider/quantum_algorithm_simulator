"""Generate paired calibration and measurement distributions for two periods."""

from budget import RATE, directions, setup, state, np
from budget_moments import operators, tables, probs, moments
from reference_faults import insert, layout

PROFILES = 128
R = 4
CASES = ("stable", "partial", "replaced")


def independent(g, active, masks, edges):
    # Components of the executed circuit from product input. A probe
    # rotation with zero target amplitude is the identity. All nuisance
    # gates are active. No component may feed two different score pairs.
    parent = list(range(18))

    def find(w):
        while parent[w] != w:
            w = parent[w]
        return w

    for line in g:
        op, j, *args = line.split()
        if op == "C":
            wires = [int(j), int(args[0])]
        elif op == "R" and (int(j) >= 16 or active[int(j)]):
            wires = [int(x[1:]) for x in args[1:]]
        else:
            assert op in ("R", "D", "H")
            continue
        for w in wires[1:]:
            parent[find(w)] = find(wires[0])
    used = set()
    for e in edges:
        mask = int(masks[e] | masks[8 + e])
        comp = {find(i) for i in range(18) if mask >> i & 1}
        assert used.isdisjoint(comp)
        used |= comp


def check_joint(seq, rows, points, table, shifts):
    # Compare complete noisy 8-score distribution per positive setting.
    err = 0.0
    index = np.arange(1 << 18)
    for s, shift in enumerate(shifts):
        edges = np.flatnonzero(shift) % 8
        codes = np.zeros(len(index), int)
        for j in edges:
            codes = 4 * codes + 2 * (rows[:, j] < 0) + (rows[:, j + 8] < 0)
        pr = abs(state(seq, points[s])) ** 2
        for w in range(18):
            pr = (1 - RATE) * pr + RATE * pr[index ^ (1 << w)]
        actual = np.bincount(codes, pr, minlength=256)
        expected = np.ones(1)
        for p in probs(table[s, edges]):
            expected = np.kron(expected, p)
        err = max(err, np.max(abs(expected - actual)))
    assert err < 1e-12
    return err


def generate(exe, plan):
    groups, seq, rows = setup(exe, plan)
    g = insert(plan, layout(plan, "local"))
    shifts = np.zeros((4, 16))
    at = np.zeros(16, int)
    masks = operators(plan)[0]
    for b, group in enumerate(groups):
        for j, w, _ in group:
            shifts[b, j] = np.pi / (2 * w)
            at[j] = b
        independent(g, shifts[b], masks, np.flatnonzero(shifts[b]) % 8)
    rng = np.random.default_rng(36101)
    theta = rng.choice([-1, 1], (PROFILES, 2, R, 16)) * rng.uniform(
        0.03, 0.09, (PROFILES, 2, R, 16)
    )
    points = []
    for t in theta:
        phi = 0.1 * directions(rng)
        new = 0.1 * directions(rng)
        partial = phi.copy().reshape(8, 3)
        i = rng.integers(4)
        partial[[i, 7 - i]] = new.reshape(8, 3)[[i, 7 - i]]
        for k, f in enumerate([phi, phi, partial.ravel(), new]):
            for a in np.vstack((shifts, t[int(k > 0)])):
                points.append(np.r_[a, f])
    vals = moments(exe, g, masks, np.array(points))
    table = tables(vals, plan, RATE)
    errs = [
        check_joint(seq, rows, points[i : i + 4], table[i : i + 4], shifts)
        for i in (0, 16, 24, len(points) - 8)
    ]
    v = table.reshape(PROFILES, 4, 4 + R, 8, 3)
    cal = probs(v[:, :, at.reshape(2, 8).T, np.arange(8)[:, None]])
    t = theta[:, [0, 1, 1, 1]].reshape(PROFILES, 4, R, 2, 8).swapaxes(-1, -2)
    return cal, t, v[:, :, 4:], max(errs)
