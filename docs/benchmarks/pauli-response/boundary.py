"""Fixed width, pulse count, degree and axis count, changing binary cut rank."""

from collections import Counter
import subprocess
import csv
import random
import sys
import tempfile
from pathlib import Path

from echo import np, bench

POINTS = np.array(
    [[0.0, 0.0, 0.0, 0.0], [0.13, -0.08, 0.17, 0.06], [-0.23, 0.19, 0.09, -0.15]]
)


def fixture(m, swaps, seed):
    rng = random.Random(seed)
    b = np.equal.outer(np.arange(m) < m // 2, np.arange(m) < m // 2)
    for _ in range(swaps):
        while True:
            u, v = rng.sample(range(m), 2)
            a = np.flatnonzero(b[u] & ~b[v])
            c = np.flatnonzero(b[v] & ~b[u])
            if len(a):
                break
        i, j = rng.choice(a), rng.choice(c)
        b[u, i] = b[v, j] = False
        b[u, j] = b[v, i] = True
    assert np.all(b.sum(0) == m // 2) and np.all(b.sum(1) == m // 2)
    # Independent random ordering within each half, fixed for the sweep.
    rng = random.Random(seed + 53)
    b = b[rng.sample(range(m), m)][:, rng.sample(range(m), m)]
    scales = np.array(
        [
            [rng.choice([-1, 1]) * (0.5 + rng.randrange(17) / 16) for _ in range(m)]
            for _ in range(4)
        ]
    )
    program = [str(2 * m), " ".join(f"Z{i}" for i in range(2 * m))]
    for k, row in enumerate(scales):
        for j, scale in enumerate(row):
            axes = (
                f"Y{j}"
                if k % 2 == 0
                else f"Y{m + j} " + " ".join(f"Z{i}" for i in np.flatnonzero(b[j]))
            )
            program.append(f"R {k} {scale} {axes}")
    return "\n".join(program), b, scales


def cluster(program, b):
    def order(v, reverse):
        keys = list(map(bytes, v))
        freq = Counter(keys)
        return sorted(
            range(len(keys)), key=lambda i: (-freq[keys[i]], keys[i]), reverse=reverse
        )

    left, right = order(b.T, False), order(b, True)
    lines = program.splitlines()
    arranged = lines[:2]
    for j, perm in enumerate([left, right] * 2):
        arranged.extend(lines[2 + j * len(b) + i] for i in perm)
    return "\n".join(arranged), b[np.ix_(right, left)]


def coordinates(b):
    # Compress column syndromes to coordinates in a column basis.
    pivots = {}
    vectors = []
    coords = []
    for col in b.T:
        v = sum(1 << int(i) for i in np.flatnonzero(col))
        c = 0
        while v:
            j = v.bit_length() - 1
            if j not in pivots:
                pivots[j] = (v, 1 << len(vectors))
                vectors.append(v)
            w, bit = pivots[j]
            v ^= w
            c ^= bit
        coords.append(c)
    return vectors, coords


def rank(cols):
    piv = {}
    for v in cols:
        while v:
            j = v.bit_length()
            if j not in piv:
                piv[j] = v
                break
            v ^= piv[j]
    return len(piv)


def boundary(b):
    m = len(b)
    groups = []
    for j in reversed(range(m)):
        groups.append((1 << (m + j), sum(1 << int(k) for k in np.flatnonzero(b[j]))))
    for i in reversed(range(m)):
        groups.append((1 << i, sum(1 << (m + int(k)) for k in np.flatnonzero(b[:, i]))))
    forms = [v for g in groups for v in g]
    before = [rank(forms[:i]) for i in range(0, len(forms) + 1, 2)]
    after = [rank(forms[i:]) for i in range(0, len(forms) + 1, 2)]
    states = [x + y - 2 * m for x, y in zip(before, after)]
    joint = [x + y - 2 * m for x, y in zip(before[1:], after)]
    return states[m], max(states), max(joint), sum(1 << j for j in joint)


def reference(b, scales, point):
    # Schrodinger calculation. In the first left rotation the ket and
    # bra may choose different bits a,a'. After the second left rotation
    # they share a final bit c. Accumulate amplitudes by the three
    # syndromes Ba, Ba', Bc. The right rotations are conditional Ry.
    vs, coords = coordinates(b)
    r = len(vs)
    assert r <= 6
    n = 1 << r
    all_masks = [0]
    for v in vs:
        all_masks += [x ^ v for x in all_masks]
    # Combine identical columns first using their eight local histories.
    # This oracle does not use the Pauli path equations or span transform.
    angles = scales * point[:, None]
    groups = {}
    idx = np.arange(8)
    for j, h in enumerate(coords):
        x, y = angles[[0, 2], j] / 2
        # row c, column a: U2[c,a] U1[a,0]
        u = np.array(
            [
                [np.cos(y) * np.cos(x), -np.sin(y) * np.sin(x)],
                [np.sin(y) * np.cos(x), np.cos(y) * np.sin(x)],
            ]
        )
        w = np.array(
            [
                (-1) ** c * u[c, a] * u[c, d]
                for c in (0, 1)
                for d in (0, 1)
                for a in (0, 1)
            ]
        )
        if h in groups:
            w = groups[h][idx[:, None] ^ idx] @ w
        groups[h] = w
    # Build reachable keys, expanding only when the span grows.
    keys = np.array([0])
    f = np.ones(1, dtype=point.dtype)
    for h, w in groups.items():
        delta = np.array(
            [
                h * (a + n * d + n * n * c)
                for c in (0, 1)
                for d in (0, 1)
                for a in (0, 1)
            ]
        )
        if not np.any(keys == h):
            keys = (keys[None, :] ^ delta[:, None]).ravel()
            f = (w[:, None] * f).ravel()
        else:
            loc = np.empty(n**3, int)
            loc[keys] = np.arange(len(keys))
            f = sum(v * f[loc[keys ^ t]] for t, v in zip(delta, w))
    assert len(keys) == n**3
    # Right overlap with Z between the two conditional states.
    rg = {}
    for j in range(len(b)):
        bit = tuple((x >> j) & 1 for x in all_masks)
        a, y = angles[[1, 3], j]
        w = np.cos(a * (1 - (idx & 1) - ((idx >> 1) & 1)) + y * (1 - 2 * (idx >> 2)))
        rg[bit] = rg.get(bit, 1) * w
    a, d, c = keys % n, (keys // n) % n, keys // (n * n)
    for bit, w in rg.items():
        v = np.array(bit)
        f *= w[v[a] + 2 * v[d] + 4 * v[c]]
    return f.sum()


def values(b, scales, point):
    # Real analytic formula uses no conjugation after continuation.
    return np.array(
        [
            reference(b, scales, point),
            *[reference(b, scales, point + 1e-25j * e).imag / 1e-25 for e in np.eye(4)],
        ]
    )


def dense(program, point):
    # Convert the final Z product to a single Z0 with CNOTs.
    from check_reference import dense as full

    lines = program.splitlines()
    n = int(lines[0])
    lines[1] = "Z0"
    lines.extend(f"C {i} 0" for i in range(1, n))
    return full("\n".join(lines), point)


def checks():
    worst = 0
    for seed in (311, 809, 1259):
        for k in (0, 2, 8):
            program, b, s = fixture(6, k, seed)
            for p in POINTS:
                err = np.max(abs(dense(program, p) - values(b, s, p)))
                assert err < 1e-11
                worst = max(worst, err)
    print("dense error", worst, file=sys.stderr)


def trials(before, after, tmp, ref):
    checks()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n seed swaps order links rank mid_bits peak_bits joint_bits joint_entries method trial nodes plan_ms reuse_us peak_MiB value_error gradient_error refusal".split()
    )
    ref.writerow("n seed swaps order binding value g0 g1 g2 g3".split())
    (tmp / "p").write_text("\n".join(" ".join(map(str, p)) for p in list(POINTS) * 5))
    cases = [(32, seed, k) for seed in (311, 809, 1259) for k in (0, 1, 2, 3, 4, 8, 32)]
    cases += [(64, 809, k) for k in (0, 2)] + [(6, 311, k) for k in (0, 2, 8)]
    cases = [(*t, "given") for t in cases] + [
        (32, seed, 4, "clustered") for seed in (311, 809, 1259)
    ]
    for m, seed, k, order in cases:
        program, b, s = fixture(m, k, seed)
        profile = b
        if order == "clustered":
            program, profile = cluster(program, b)
        (tmp / "g").write_text(program)
        r = len(coordinates(b)[0])
        widths = boundary(profile)
        assert widths[0] == 2 * r
        expected = None
        for trial in range(3):
            runs = [("before", before), ("after", after)]
            if trial % 2:
                runs.reverse()
            for mode, exe in runs:
                _, rss, rows = bench.measure([exe, tmp / "g", tmp / "p"])
                gates, rot, active, rank, free, ok, nodes, paths, ns = map(int, rows[0])
                assert (gates, rot, active, rank, free, ok) == (
                    4 * m,
                    4 * m,
                    4 * m,
                    2 * m,
                    2 * m,
                    1,
                )
                us = err = grad = ""
                refusal = ""
                if mode == "after" and (r <= 5 or order == "clustered"):
                    assert paths != -1
                if mode == "before" and m >= 32:
                    assert paths == -1
                if paths == -1:
                    refusal = subprocess.run(
                        [exe, tmp / "g", tmp / "p"],
                        capture_output=True,
                        text=True,
                        check=True,
                    ).stderr.strip()
                    assert refusal.endswith("budget")
                if paths != -1:
                    if expected is None:
                        expected = np.array([values(b, s, p) for p in POINTS])
                        for j, vec in enumerate(expected):
                            ref.writerow([2 * m, seed, k, order, j, *vec])
                    data = np.array(rows[1:])
                    assert data.shape == (15, 6)
                    us = np.median(data[3:, 0]) / 1000
                    diff = abs(data[:, 1:] - np.tile(expected, (5, 1)))
                    err, grad = diff[:, 0].max(), diff[:, 1:].max()
                    assert err < 1e-11 and grad < 1e-10, (m, k, err, grad)
                out.writerow(
                    [
                        2 * m,
                        seed,
                        k,
                        order,
                        b.sum(),
                        r,
                        *widths,
                        mode,
                        trial,
                        nodes if paths != -1 else -1,
                        ns / 1e6,
                        us,
                        rss,
                        err,
                        grad,
                        refusal,
                    ]
                )
                sys.stdout.flush()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as t, open(sys.argv[3], "w") as f:
        trials(*sys.argv[1:3], Path(t), csv.writer(f, lineterminator="\n"))
