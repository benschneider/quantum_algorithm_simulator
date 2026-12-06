"""Pilot conditional measurements for one round of Bell-pair purification."""

import csv
from pathlib import Path
import sys
import numpy as np
from joint import physical
from latent_output import table


def check(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("angle signs input_fidelity acceptance fidelity x_b max_error".split())
    base = ["H 0", "C 0 1", "H 2", "C 2 3", "R 0 1 X1", "R 1 1 X3", "C 0 2", "C 1 3"]
    for theta in [0, 0.2, 0.5, 0.8, 1.0, np.pi / 2]:
        p = np.sin(theta / 2) ** 2
        accept = (1 - p) ** 2 + p**2
        for name, signs in [
            ("shared", [(1, 1), (-1, -1)]),
            ("independent", [(1, 1), (-1, -1), (1, -1), (-1, 1)]),
            ("opposite", [(1, -1), (-1, 1)]),
        ]:
            means = []
            err = 0.0
            for axis, sites in [
                ("X", [0, 1]),
                ("Y", [0, 1]),
                ("Z", [0, 1]),
                ("X", [1]),
            ]:
                g = base.copy()
                for i in sites:
                    if axis == "Y":
                        g.append(f"D {i}")
                    if axis in "XY":
                        g.append(f"H {i}")
                rows = [[2, 3], sites]
                v = np.zeros(4)
                for sign in signs:
                    a = theta * np.array(sign)
                    t = table(exe, 4, g, rows, a, 0.0)
                    ref = physical(4, g, rows, a)
                    err = max(err, max(abs(t - ref)))
                    v += t / len(signs)
                success = v[0] + v[2]
                err = max(err, abs(success - accept))
                means.append((v[0] - v[2]) / success)
            xx, yy, zz, xb = means
            fid = (1 + xx - yy + zz) / 4
            expected = -2 * (1 - p) * p / accept * np.mean([s * t for s, t in signs])
            err = max(err, abs(fid - (1 - p) ** 2 / accept), abs(xb - expected))
            assert err < 1e-12
            out.writerow([theta, name, 1 - p, success, fid, xb, err])


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
