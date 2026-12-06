"""Recover every physical bit from many noisy logical readings."""

import csv
from pathlib import Path
import sys
from joint import encoded, physical, np
from joint_sampling import sample


def check(exe):
    n = 128
    shots = 65536
    rate = 0.01
    gates, parities, logical = encoded(n, 0)
    theta = np.random.default_rng(36304).uniform(-0.05, 0.05, len(gates))
    m = np.zeros((n, n), np.uint8)
    for j, row in enumerate(parities):
        m[j, row] = 1
    # The encoded X of each logical bit forms the dual basis.
    x = np.zeros_like(m)
    for j in range(n):
        for label in gates[5 * (j // 2) + j % 2].split()[3:]:
            x[j, int(label[1:])] = 1
    assert np.array_equal(x.T @ m % 2, np.eye(n))
    # Independent logical pair references, not tables from Quantsim.
    ideal = np.ones(n)
    for j in range(0, n, 2):
        g = []
        for k in range(5 * j // 2, 5 * j // 2 + 5):
            a, sites = logical[k]
            g.append(f"R {k} 1 " + " ".join(f"{a}{w - j}" for w in sites))
        p = physical(2, g, [[0], [1]], theta)
        idx = x[j] + 2 * x[j + 1]
        chars = np.arange(4)[:, None] & idx
        ideal *= p @ (1 - 2 * (np.bitwise_count(chars) % 2).astype(int))
    expected = ideal * (1 - 2 * rate)
    wrong = ideal * (1 - 2 * rate) ** (x.T.astype(int) @ m.sum(1).astype(int))
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "budget wire logical_weight expected observed independent_model".split()
    )
    for b in (0, 1048576):
        _, _, lines = sample(exe, n, gates, parities, theta, rate, shots, "raw", b)
        values = np.array([list(map(int, s.split())) for s in lines], dtype=np.uint64)
        assert values.shape == (shots, 2)
        for j, col in enumerate(x.T):
            mask = np.array(
                [sum(1 << int(i) for i in np.flatnonzero(v)) for v in np.split(col, 2)],
                dtype=np.uint64,
            )
            odd = (
                np.bitwise_count((mask[0] & values[:, 0]) ^ (mask[1] & values[:, 1]))
                % 2
            )
            got = 1.0 - 2 * odd.mean()
            bound = np.sqrt(2 * (1 - expected[j] ** 2) * 24 / shots) + 32 / shots
            assert abs(got - expected[j]) < bound
            out.writerow([b, j, col.sum(), expected[j], got, wrong[j]])


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
