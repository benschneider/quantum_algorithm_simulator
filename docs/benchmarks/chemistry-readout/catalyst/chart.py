"""Classical coordinate controls for the fully expressive signed-state benchmark."""

import csv
import sys
import tempfile

import numpy as np
from scipy.optimize import minimize
from convergence import angles, bridge, generate
from haar import panel


def stereo(z):
    q = z * 0.25
    d = 1 + q @ q
    x = np.r_[2 / d - 1, 2 * q / d]

    def grad(w):
        return 0.5 / d * (w[1:] - q * (w[0] + w @ x))

    return x, grad


def normalized(z):
    # N parameters with a redundant radial direction. Match initial tangent scale.
    v = z * 0.5
    v[0] += 1
    norm = np.linalg.norm(v)
    x = v / norm

    def grad(w):
        return 0.5 / norm * (w - x * (w @ x))

    return x, grad


def checks():
    rng = np.random.default_rng(311)
    for n in (2, 8, 64):
        for radius in (0.0, 0.01, 1.0, 4.0, 12.0):
            a = rng.normal(size=n - 1)
            a *= radius / np.linalg.norm(a)
            x, grad = stereo(a)
            jac = np.array([grad(w) for w in np.eye(n)])
            expect = np.eye(n - 1) * (0.5 / (1 + radius**2 / 16)) ** 2
            assert np.max(abs(jac.T @ jac - expect)) < 1e-14
            assert abs(x @ x - 1) < 1e-14
            # Complex-step differentiation of the rational map.
            ref = np.array(
                [stereo(a + 1e-20j * v)[0].imag * 1e20 for v in np.eye(n - 1)]
            ).T
            assert np.max(abs(ref - jac)) < 1e-14


def optimize(tree, m, mode):
    chart = stereo if mode == "stereo" else normalized
    m = m - np.eye(len(m)) * m[0, 0]
    z = np.zeros(len(m) - int(mode == "stereo"))

    def obj(z):
        x, grad = chart(z)
        hx = m @ x
        norm = x @ x
        energy = x @ hx / norm
        return energy, grad(2 * (hx - energy * x) / norm)

    result = minimize(
        obj,
        z,
        jac=True,
        method="L-BFGS-B",
        options=dict(maxiter=200, ftol=1e-15, gtol=1e-10, maxls=30),
    )
    x, _ = chart(result.x)
    y = tree.state(angles(x))
    diff = np.linalg.norm(y - x)
    assert diff < 1e-13
    energy = y @ (m @ y) / (y @ y)
    return result.nfev, energy, np.linalg.norm(m @ y - energy * y), diff


def run(tree, source):
    checks()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        ["family", "group", "case", "mode", "calls", "error", "residual", "state_error"]
    )
    for family, group, case, m in panel(source):
        exact = np.linalg.eigvalsh(m)[0] - m[0, 0]
        for mode in ("stereo", "normalized"):
            calls, energy, residual, diff = optimize(tree, m, mode)
            out.writerow(
                [family, group, case, mode, calls, abs(energy - exact), residual, diff]
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(bridge(tmp), generate())
