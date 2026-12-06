"""Matched full-gradient vs expectation-only queries on the same plans."""

import csv
import json
from pathlib import Path
import sys
from budget_moments import moments, operators, np
from reference_faults import insert, layout


def run(exe, plan):
    rng = np.random.default_rng(35926)
    pts = rng.uniform(-0.1, 0.1, (1024, 40))
    args = exe, insert(plan, layout(plan, "local")), operators(plan)[0], pts
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("trial gradient build_ns eval_ns points moments".split())
    ref = None
    for i in range(11):
        for g in [i % 2, 1 - i % 2]:
            timing = []
            x = moments(*args, timing=timing, grad=g)
            if ref is None:
                ref = x
            assert np.array_equal(x.view(np.uint64), ref.view(np.uint64))
            out.writerow([i, g, *timing, *x.shape])


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), json.load(open(sys.argv[2]))["plans"][-1])
