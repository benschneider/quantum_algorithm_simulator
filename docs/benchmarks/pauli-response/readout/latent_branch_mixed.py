"""Check the branch formula for circuits with noncommuting unitary gates."""

import csv
from pathlib import Path
import random
import sys
import numpy as np
from latent import run
from latent_audit import fourier
from latent_compare import bits, project
from latent_recovery import completion
from joint import physical


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("width trial checks pauli_weight syndrome contrast max_error".split())
    rng = random.Random(37002)
    for n in (6, 10, 14):
        for trial in range(16):
            r = min(5, n - 2)
            seq = [f"R {i} 1 Y{i}" for i in range(r)]
            for k in range(8):
                i, j = rng.sample(range(r), 2)
                seq += [
                    f"S {i}",
                    f"R {k % r} -0.75 {rng.choice('XYZ')}{i} {rng.choice('XYZ')}{j}",
                ]
            for _ in range(6 * n):
                i, j = rng.sample(range(n), 2)
                seq.append(f"C {i} {j}")
            seq += [f"X {j}" for j in rng.sample(range(n), n // 2)]
            params = [rng.uniform(-1.5, 1.5) for _ in range(r)]
            offset, basis, _ = run(
                exe, n, seq, [[j] for j in range(n)], np.array([params])
            )
            cols = sum(basis, [])
            assert len(cols) == r
            checks = completion(cols, n)[r:]
            while True:
                pauli = [rng.choice("IXYZ") for _ in range(n)]
                flip = sum(1 << i for i, v in enumerate(pauli) if v in "XY")
                delta = project(flip, checks)
                if delta:
                    break
            words = " ".join(a + str(i) for i, a in enumerate(pauli) if a != "I")
            op = f"R {r} 1 " + words
            probe = f"R {r + 1} 1 " + words
            wire = next(bits(flip))
            z = [f"S {wire}"] * 2
            actual = rng.uniform(0.0, 0.05)
            p = fourier(checks, 0, actual)
            ix = np.arange(len(p))
            rows = [list(bits(c)) for c in checks]
            err = 0.0
            theta = rng.uniform(-1, 1)
            for toggle in (False, True):
                for alpha in (0, np.pi / 2, -np.pi / 2):
                    g = seq + (z + [op] + z if toggle else [op]) + [probe]
                    v = physical(n, g, rows, params + [theta, alpha], actual)[
                        ix ^ project(offset, checks)
                    ]
                    q = np.sin((alpha + (-theta if toggle else theta)) / 2) ** 2
                    expect = (1 - q) * p + q * p[ix ^ delta]
                    err = max(err, max(abs(v - expect)))
            assert err < 1e-11
            out.writerow(
                [
                    n,
                    trial,
                    len(checks),
                    len(words.split()),
                    delta,
                    0.5 * abs(p - p[ix ^ delta]).sum(),
                    err,
                ]
            )


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
