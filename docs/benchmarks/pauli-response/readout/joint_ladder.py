"""Check the joint plan on the four calibration settings."""

import csv
import json
from pathlib import Path
import sys

from calibration_ladder import setup, directions
from reference_faults import insert, layout
from budget_moments import operators
from joint import run, physical, expand, np


def check(exe, plan):
    groups, _, _ = setup(exe, plan)
    masks = operators(plan)[0]
    seq = insert(plan, layout(plan, "local"))
    rng = np.random.default_rng(36204)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("setting groups moments max_error".split())
    for i, group in enumerate(groups):
        active = [j for j, _, _ in group]
        g = [
            s
            for s in seq
            if not s.startswith("R ")
            or int(s.split()[1]) >= 16
            or int(s.split()[1]) in active
        ]
        shift = np.zeros(16)
        shift[active] = np.pi / 2
        vals = np.array([np.r_[shift, 0.1 * directions(rng)] for _ in range(4)])
        p = [
            [w for w in range(18) if int(masks[j]) >> w & 1]
            for k in active
            for j in [k % 8, k % 8 + 8]
        ]
        part, tables, _ = run(exe, 18, g, p, vals, 0.01)
        assert part == [[0, 1], [2, 3], [4, 5], [6, 7]]
        err = max(
            np.max(abs(expand(part, t) - physical(18, g, p, v, 0.01)))
            for v, t in zip(vals, tables)
        )
        assert err < 1e-11
        out.writerow([i, len(part), sum(2 ** len(b) - 1 for b in part), err])


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(), json.load(open(sys.argv[2]))["plans"][-1])
