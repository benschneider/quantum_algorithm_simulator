"""Exact Qulacs CPU comparison. Run with qulacs==0.6.14 and Python 3.11.

With --block 0 evolve the complete state vector (small widths only).
Positive block sizes group consecutive field terms and their right-hand
interaction terms, contracting the exact reverse light cone of each group.
Both modes use Qulacs C++ backprop for derivatives with respect to gate angles.

Example: python vqe-qulacs.py --wires 64 --block 2 --trials 1
Each elapsed time starts with constructing circuits and observables, includes
the full optimizer, and ends before the independent trace comparison.
Package import and Python startup are excluded. Timings in vqe-qulacs.csv
use one fresh process per trial: five screens of (8, 0/1/2/4), (64, 1/2/3/4/6/8)
and nine finalist trials of (8, 0/4), (64, 1/2). Each round shuffles these
case lists with random.Random(53 + trial) or random.Random(507 + trial).
"""

import argparse
import csv
import math
import os
from pathlib import Path
import sys
from time import perf_counter

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from qulacs import Observable, ParametricQuantumCircuit, QuantumState


class ObjectiveBlock:
    def __init__(self, n, first, stop, full):
        # Each CZ layer commutes internally. Only gates touching the support
        # before that layer can contribute, so expand by one neighbor per side.
        # At the output, ZZ terms commute with every CZ; only X origins expand.
        lo, hi = first, min(n, stop + 1)
        layers = []
        for layer in reversed(range(3)):
            end = stop if layer == 2 else hi
            edges = range(max(0, lo - 1), min(n - 1, end))
            lo, hi = max(0, lo - 1), max(hi, min(n, end + 1))
            if full:
                lo, hi, edges = 0, n, range(n - 1)
            layers.append((layer, range(lo, hi), edges))

        self.circuit = ParametricQuantumCircuit(hi - lo)
        self.state = QuantumState(hi - lo)
        self.observable = Observable(hi - lo)
        self.offsets = []
        for layer, wires, edges in reversed(layers):
            for q in wires:
                self.offsets.append(0.09 * q + 0.17 * layer)
                # Qulacs uses exp(+i theta P/2). RZ differs from our phase
                # gate by a constant global phase, invisible to this objective.
                self.circuit.add_parametric_RY_gate(q - lo, 0.0)
                self.circuit.add_RZ_gate(q - lo, -(0.27 + 0.07 * q + 0.11 * layer))
            for q in edges:
                self.circuit.add_CZ_gate(q - lo, q - lo + 1)
        for q in range(first, stop):
            self.observable.add_operator(-0.7, f"X {q - lo}")
            if q + 1 < n:
                self.observable.add_operator(-1.0, f"Z {q - lo} Z {q - lo + 1}")

    def energy(self, theta):
        for i, offset in enumerate(self.offsets):
            self.circuit.set_parameter(i, -(theta + offset))
        self.state.set_zero_state()
        self.circuit.update_quantum_state(self.state)
        return self.observable.get_expectation_value_single_thread(self.state)

    def gradient(self):
        # The current angle was bound by the preceding accepted energy call.
        return -sum(self.circuit.backprop(self.observable))


def optimize(n, block):
    start = perf_counter()
    if block == 0 and n > 20:
        raise ValueError("full-state mode is limited to 20 wires in this benchmark")
    groups = [
        ObjectiveBlock(n, q, min(q + (block or n), n), block == 0)
        for q in range(0, n, block or n)
    ]
    setup = perf_counter() - start
    evaluations = 0

    def evaluate(x):
        nonlocal evaluations
        evaluations += 1
        return sum(group.energy(x) for group in groups)

    trace = []
    theta = 0.37
    value = evaluate(theta)
    while True:
        grad = sum(group.gradient() for group in groups)
        inverse = 1.0 / n
        if trace:
            prev_theta, _, prev_grad = trace[-1]
            if grad != prev_grad:
                secant = (theta - prev_theta) / (grad - prev_grad)
                if math.isfinite(secant) and secant > 0.0:
                    inverse = secant
        trace.append((theta, value, grad))
        if abs(grad) < 1e-6:
            break
        assert len(trace) < 40
        step = min(0.35, max(-0.35, -grad * inverse))
        while True:
            new = evaluate(theta + step)
            if new <= value + 1e-4 * step * grad:
                theta, value = theta + step, new
                break
            step *= 0.5
            assert abs(step) > 1e-14
    return (
        perf_counter() - start,
        setup,
        evaluations,
        trace,
        len(groups),
        max(group.state.get_qubit_count() for group in groups),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wires", type=int, choices=(8, 64), required=True)
    parser.add_argument("--block", type=int, required=True)
    parser.add_argument("--trials", type=int, default=3)
    args = parser.parse_args()
    assert args.block >= 0 and args.trials > 0
    with Path(__file__).with_name("vqe-adjoint.csv").open() as f:
        reference = [
            r
            for r in csv.DictReader(f)
            if int(r["wires"]) == args.wires
            and r["method"] == "adjoint"
            and r["trial"] == "0"
        ]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "wires",
            "block",
            "trial",
            "elapsed_s",
            "setup_s",
            "objective_evaluations",
            "groups",
            "peak_cone_wires",
            "iteration",
            "theta",
            "energy",
            "gradient",
        ]
    )
    for trial in range(args.trials):
        elapsed, setup, calls, trace, groups, peak = optimize(args.wires, args.block)
        assert len(trace) == len(reference) and calls == int(
            reference[0]["evaluations"]
        )
        for i, ((t, e, g), r) in enumerate(zip(trace, reference)):
            for value, key, tol in [
                (t, "theta", 1e-9),
                (e, "energy", 1e-10),
                (g, "gradient", 1e-8),
            ]:
                assert abs(value - float(r[key])) < tol, (i, key, value, r[key])
            writer.writerow(
                [
                    args.wires,
                    args.block,
                    trial,
                    elapsed,
                    setup,
                    calls,
                    groups,
                    peak,
                    i,
                    t,
                    e,
                    g,
                ]
            )


if __name__ == "__main__":
    main()
