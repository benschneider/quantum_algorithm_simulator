"""Exact TensorCircuit/JAX CPU comparator. Run from the repository root."""

import argparse
import csv
import sys
from pathlib import Path
from time import perf_counter

import jax

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
import tensorcircuit as tc

tc.set_backend("jax")
tc.set_dtype("complex128")


def make_objective(n, width):
    # Three commuting CZ layers expand a local Pauli's backward cone by at
    # most three wires on each side. ZZ commutes with the last CZ layer
    # and expands at most twice. Both cones fit in [q-3,q+3].
    if not 7 <= width <= n:
        raise ValueError("window must cover the full light cone")

    windows = n - width + 1
    x = np.zeros((windows, width))
    zz = np.zeros_like(x)
    for wire in range(n):
        start = min(max(0, wire - 3), n - width)
        x[start, wire - start] = -0.7
        if wire + 1 < n:
            zz[start, wire - start] = -1.0
    basis = np.arange(1 << width)
    flip = 1 << np.arange(width - 1, -1, -1)
    indices = jnp.array(basis ^ flip[:, None])
    spin = 1 - 2 * ((basis & flip[:, None]) != 0)
    diagonal = jnp.array(zz[:, :-1] @ (spin[:-1] * spin[1:]))
    x = jnp.array(x)

    def window_state(theta, start):
        circuit = tc.Circuit(width)
        for layer in range(3):
            for q in range(width):
                wire = start + q
                circuit.ry(q, theta=theta + 0.09 * wire + 0.17 * layer)
                circuit.rz(q, theta=0.27 + 0.07 * wire + 0.11 * layer)
            for q in range(width - 1):
                circuit.cz(q, q + 1)
        return circuit.state()

    def objective(theta):
        psi = jax.vmap(window_state, in_axes=(None, 0))(theta, jnp.arange(windows))
        probs = (psi.conj() * psi).real
        x_terms = (psi[:, None, :].conj() * psi[:, indices]).real.sum(axis=-1)
        return (diagonal * probs).sum() + (x * x_terms).sum()

    return jax.jit(jax.value_and_grad(objective))


def optimize(n, vg):
    theta = 0.37
    last = None
    trace = []
    energy, gradient = map(float, vg(theta))
    while len(trace) < 40:
        trace.append((theta, energy, gradient))
        if abs(gradient) < 1e-6:
            return trace
        inv = 1.0 / n
        if last and gradient != last[1]:
            secant = (theta - last[0]) / (gradient - last[1])
            if np.isfinite(secant) and secant > 0:
                inv = secant
        step = np.clip(-gradient * inv, -0.35, 0.35).item()
        last = theta, gradient
        while True:
            next_energy, next_gradient = map(float, vg(theta + step))
            if next_energy <= energy + 1e-4 * step * gradient:
                theta += step
                energy, gradient = next_energy, next_gradient
                break
            step *= 0.5
            assert abs(step) > 1e-14
    raise RuntimeError("optimizer failed to converge")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--window", type=int, choices=(7, 8), default=7)
    args = parser.parse_args()
    with Path("docs/benchmarks/vqe-adjoint.csv").open() as f:
        refs = [
            r
            for r in csv.DictReader(f)
            if r["method"] == "adjoint" and r["trial"] == "0"
        ]
    out = csv.writer(sys.stdout)
    out.writerow(
        [
            "wires",
            "window",
            "trial",
            "setup_s",
            "optimize_s",
            "iteration",
            "theta",
            "energy",
            "gradient",
        ]
    )
    for n in (8, 64):
        start = perf_counter()
        vg = make_objective(n, args.window)
        setup = perf_counter() - start
        for trial in range(5):
            start = perf_counter()
            trace = optimize(n, vg)
            elapsed = perf_counter() - start
            ref = [r for r in refs if int(r["wires"]) == n]
            assert len(ref) == len(trace)
            for i, ((theta, energy, grad), r) in enumerate(zip(trace, ref)):
                assert abs(theta - float(r["theta"])) < 1e-8
                assert abs(energy - float(r["energy"])) < 1e-9
                assert abs(grad - float(r["gradient"])) < 1e-8
                out.writerow(
                    [
                        n,
                        args.window,
                        trial,
                        setup if trial == 0 else 0,
                        elapsed,
                        i,
                        theta,
                        energy,
                        grad,
                    ]
                )
            sys.stdout.flush()


if __name__ == "__main__":
    main()
