"""Compare linear-work Haar coordinates with balanced Walsh coordinates."""

import csv
import sys
import tempfile

import numpy as np
from convergence import bridge, generate, matrix
from variational import optimize


def identity(tree):
    # At the uniform tree, the scaled angle Jacobian followed by Haar
    # analysis maps every angle to its own physical component, with length 1/2.
    rng = np.random.default_rng(311)
    err = 0.0
    for n in (1, 2, 8, 64, 512):
        w = rng.normal(size=n)
        assert np.linalg.norm(tree.haar(tree.haar(w), True) - w) < 1e-12
        a = np.full(n - 1, np.pi / 2)
        scale = 2.0 ** (0.5 * np.floor(np.log2(np.arange(1, n))))
        g = scale * tree.grad(a, tree.haar(w, True))
        if n > 1:
            err = max(err, np.max(np.abs(g - 0.5 * w[1:])))
    assert err < 1e-13
    print("initial Jacobian check", err, file=sys.stderr)


def panel(source):
    for e, w, n, h, eri, _ in source:
        yield "molecule", n, f"{e}/{w}", matrix(n, h, eri)
    for seed in (311, 312, 313, 314, 315):
        v = np.random.default_rng(seed).normal(size=128)
        v[0] = 0.0
        v /= np.linalg.norm(v)
        for overlap in (0.99, 0.1, 0.0):
            x = v * np.sqrt(1 - overlap**2)
            x[0] = overlap
            yield "projector", overlap, seed, -np.outer(x, x)


def run(tree, source):
    identity(tree)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        ["family", "group", "case", "mode", "calls", "error", "residual", "grad_error"]
    )
    for family, group, case, m in panel(source):
        exact = np.linalg.eigvalsh(m)[0] - m[0, 0]
        for mode in ("balanced", "haar"):
            result = optimize(tree, m, mode, case == "2.0/2.8")
            out.writerow(
                [
                    family,
                    group,
                    case,
                    mode,
                    result["nfev"],
                    abs(result["energy"] - exact),
                    result["residual"],
                    result["grad_check"],
                ]
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(bridge(tmp), generate())
