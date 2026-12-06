"""Summarize optimization accuracy and objective evaluations across the two panels."""

import csv
import itertools
import math
from statistics import median


def summarize(path, control):
    with open(path) as f:
        r = list(csv.DictReader(f))
    modes = ["plain", "mixed", "balanced", "reflection"]
    key = "overlap" if control else "orbitals"
    err = "error" if control else "error_Eh"
    groups = ["0.99", "0.1", "0.0"] if control else ["4", "6"]
    ids = ["seed"] if control else ["ethylene_A", "water_A"]
    panel = (
        {("311",), ("312",), ("313",)}
        if control
        else {
            (str(e), str(w))
            for far in (12.0, 24.0)
            for e, w in itertools.product((2.0, far), (2.8, 3.6, far))
        }
    )
    assert len(r) == len(panel) * len(groups) * len(modes)
    print(
        key,
        "mode",
        "max_error",
        "median_evals",
        "max_residual",
        "max_padding",
        "max_gradient_error",
    )
    for k, mode in itertools.product(groups, modes):
        g = [x for x in r if x[key] == k and x["mode"] == mode]
        assert {tuple(x[v] for v in ids) for x in g} == panel

        def largest(col):
            a = [abs(float(x[col])) for x in g if x[col]]
            assert all(map(math.isfinite, a))
            return max(a) if a else None

        grad = largest("grad_check")
        if not control:
            assert grad is not None and grad < 1e-11
        if mode in ("balanced", "reflection") and not control:
            assert (
                largest(err) < 1e-10
                and largest("residual") < 1e-6
                and largest("padding") < 1e-6
            )
        print(
            k,
            mode,
            *(
                f"{v:.3g}" if v is not None else "-"
                for v in (
                    largest(err),
                    median(float(x["nfev"]) for x in g),
                    largest("residual"),
                    largest("padding"),
                    grad,
                )
            ),
        )


if __name__ == "__main__":
    summarize("variational.csv", False)
    summarize("variational_control.csv", True)
