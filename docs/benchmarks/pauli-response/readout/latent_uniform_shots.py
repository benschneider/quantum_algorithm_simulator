"""Check wide physical shots from the uniform quotient against logical Qulacs."""

import csv
from pathlib import Path
import sys
import numpy as np
from latent_uniform import fixture
from latent_diagnosis import reference
from joint import physical
from latent_compare import dual, project
from joint_sampling import sample


def check(exe, phase=False):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("rate budget kind cases max_error band_fraction".split())
    g, logical, inv = fixture(128, 64, phase)
    # Transpose inverse rows to inverse columns, invert and transpose again.
    cols_inv = [project(1 << j, inv) for j in range(128)]
    rows = dual(cols_inv, 128)
    cols = [project(1 << j, rows) for j in range(128)]
    theta = np.random.default_rng(37206).uniform(-1, 1, len(logical))
    pairs = []
    for i in range(0, 64, 2):
        seq = [
            (axis, sites, v)
            for (axis, sites), v in zip(logical, theta)
            if sites[0] in (i, i + 1)
        ]
        if phase:
            gates = [
                f"R {k} 1 " + " ".join(a + str(j - i) for j in sites)
                for k, (a, sites, v) in enumerate(seq)
            ] + ["H 0"]
            pairs.append(physical(2, gates, [[0], [1]], [v for a, s, v in seq]))
        else:
            pairs.append(reference([i, i + 1], seq))

    def ideal(w):
        m = project(w, cols)
        if m >> 64:
            return 0.0
        return np.prod(
            [
                sum(
                    v * (-1) ** (((m >> (2 * i)) & k).bit_count() % 2)
                    for k, v in enumerate(p)
                )
                for i, p in enumerate(pairs)
            ]
        )

    cases = {
        "active": inv[:64],
        "pair": [inv[i] ^ inv[i + 1] for i in range(0, 64, 2)],
        "uniform": inv[64:],
        "cross": [inv[i] ^ inv[i + 64] for i in range(64)],
        "physical": [1 << i for i in range(128)],
    }
    for rate in (0, 0.01):
        for budget in (0, 1 << 20):
            _, _, lines = sample(
                exe,
                128,
                g,
                [[i] for i in range(128)],
                theta,
                rate,
                65536,
                "uniform_raw",
                budget,
            )
            vals = np.array(
                [list(map(int, line.split())) for line in lines], dtype=np.uint64
            )
            assert vals.shape == (65536, 2)
            for kind, masks in cases.items():
                err = frac = 0.0
                for w in masks:
                    ref = ideal(w) * (1 - 2 * rate) ** w.bit_count()
                    v = (vals[:, 0] & np.uint64(w % 2**64)) ^ (
                        vals[:, 1] & np.uint64(w >> 64)
                    )
                    diff = abs(1 - 2 * (np.bitwise_count(v) % 2).mean() - ref)
                    err = max(err, diff)
                    frac = max(
                        frac, diff / (np.sqrt(48 * (1 - ref**2) / len(v)) + 32 / len(v))
                    )
                assert frac < 1
                out.writerow([rate, budget, kind, len(masks), err, frac])


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(), sys.argv[2:] == ["phase"])
