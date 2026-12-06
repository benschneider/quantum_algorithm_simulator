"""Independent 60-digit recurrence for the exact binary64 input angles."""

import sys
import json
from pathlib import Path


def high():
    import mpmath as mp

    mp.mp.dps = 60
    for row in json.load(sys.stdin):
        even, odd = mp.mpf(1), mp.mpf(0)
        for a, b in zip(row[::2], row[1::2]):
            x, y = [mp.sin(mp.mpf(v) / 2) ** 2 for v in (a, b)]
            g, h = (1 - x) * (1 - y), x * y
            even, odd = even * g + odd * h, odd * g + even * h
        print(
            mp.nstr(mp.log(even + odd), 60),
            mp.nstr(even / (even + odd), 60),
            mp.nstr(even + odd, 60),
        )


def check(exe, py):
    import csv
    import subprocess
    import numpy as np
    from latent_repeater import circuit, vectors, events

    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "links regime first_delivery first_fidelity log_error fidelity_error".split()
    )
    for m in (2, 4, 8, 16, 32, 64, 128):
        g, r = circuit(m)
        for name, pts in vectors(m):
            v, _, _ = events(exe, m, g, r, pts)
            lines = subprocess.check_output(
                [py, __file__, "high"], input=json.dumps(pts.tolist()), text=True
            ).splitlines()
            vals = [line.split() for line in lines]
            logerr = max(abs(float(t[0]) - x[0]) for t, x in zip(vals, v, strict=True))
            fiderr = max(
                abs(float(t[1]) - np.exp(x[1] - x[0])) for t, x in zip(vals, v)
            )
            assert max(logerr, fiderr) < 1e-10
            out.writerow([m, name, vals[0][2], vals[0][1], logerr, fiderr])


if __name__ == "__main__":
    if sys.argv[1] == "high":
        high()
    else:
        check(Path(sys.argv[1]).resolve(), sys.argv[2])
