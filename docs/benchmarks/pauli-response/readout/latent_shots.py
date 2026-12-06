"""Check physical shots against withheld logical-pair moments."""

import csv
from pathlib import Path
import sys
from joint import encoded, physical, np
from joint_sampling import sample


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("rate budget kind count max_error max_band_fraction".split())
    n = 128
    shots = 65536
    gates, decode, logical = encoded(n, 0)
    theta = np.random.default_rng(36504).uniform(-0.2, 0.2, len(gates))
    # Predictions from logical Qulacs states, projected to physical parities.
    x = [
        sum(1 << int(t[1:]) for t in gates[5 * (j // 2) + j % 2].split()[3:])
        for j in range(n)
    ]
    z = [sum(1 << w for w in row) for row in decode]
    pair = []
    for j in range(0, n, 2):
        seq = []
        for k in range(5 * j // 2, 5 * j // 2 + 5):
            a, ws = logical[k]
            seq.append(f"R {k} 1 " + " ".join(f"{a}{w - j}" for w in ws))
        pair.append(physical(2, seq, [[0], [1]], theta))
    subsets = {
        "single": [1 << j for j in range(n)],
        "logical": z,
        "logical_pair": [z[j] ^ z[j + 1] for j in range(0, n, 2)],
        "distant": [(1 << j) ^ (1 << (j + 64)) for j in range(64)],
    }

    def ideal(m):
        val = 1.0
        for j, p in enumerate(pair):
            a = (-1) ** ((m & x[2 * j]).bit_count() % 2)
            b = (-1) ** ((m & x[2 * j + 1]).bit_count() % 2)
            val *= p @ [1, a, b, a * b]
        return val

    for rate in (0, 0.01):
        for budget in (0, 1 << 20):
            _, _, lines = sample(
                exe,
                n,
                gates,
                [[j] for j in range(n)],
                theta,
                rate,
                shots,
                "linear_raw",
                budget,
            )
            vals = np.array(
                [list(map(int, line.split())) for line in lines], dtype=np.uint64
            )
            assert vals.shape == (shots, 2)
            for kind, masks in subsets.items():
                err = frac = 0.0
                for m in masks:
                    expected = ideal(m) * (1 - 2 * rate) ** m.bit_count()
                    v = (vals[:, 0] & np.uint64(m % 2**64)) ^ (
                        vals[:, 1] & np.uint64(m >> 64)
                    )
                    got = 1 - 2 * (np.bitwise_count(v) % 2).mean()
                    d = abs(got - expected)
                    err = max(err, d)
                    frac = max(
                        frac,
                        d / (np.sqrt(2 * (1 - expected**2) * 24 / shots) + 32 / shots),
                    )
                assert frac < 1.0
                out.writerow([rate, budget, kind, len(masks), err, frac])


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
