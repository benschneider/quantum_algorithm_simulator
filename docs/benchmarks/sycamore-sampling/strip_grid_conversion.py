"""Compare conversion with preparation in the requested layout on phase-decorated grids."""

import argparse
import json
import sys
from time import perf_counter

import cirq
import numpy as np

from hardware_label_readout import amplitudes
from layout_row_zip import convert
from strip_full import guarded_worker, peak_rss
from strip_moving import regroup
from strip_replay_certificate import certified_bonds
from strip_mps import StripMPS
from strip_window import squared_overlap
from strip_window_full import single_thread_env


def run(bridges):
    rows, cols, cap = 5, 8, 32
    wires = cirq.LineQubit.range(rows * cols)
    source = [wires[i * cols : (i + 1) * cols] for i in range(rows)]
    target = [wires[i::cols] for i in range(cols)]
    # Every horizontal edge and staggered vertical bridges. At most five CZs
    # cross any cut between whole strips in either ordering.
    edges = [
        (r * cols + c, r * cols + c + 1) for r in range(rows) for c in range(cols - 1)
    ]
    for r in range(rows - 1):
        for j in range(bridges):
            c = (3 * j + r) % cols
            edges.append((r * cols + c, (r + 1) * cols + c))
    theta = np.sqrt(np.arange(1, 41)) / 7
    circuit = cirq.Circuit(cirq.Moment(cirq.H(q) for q in wires))
    circuit += cirq.Circuit(
        cirq.Moment(
            cirq.ZPowGate(exponent=t / np.pi)(q)
            for q, t in zip(wires, theta, strict=True)
        )
    )
    circuit += cirq.Circuit(cirq.CZ(wires[i], wires[j]) for i, j in edges)
    probe = 19
    circuit.append(cirq.H(wires[probe]), strategy=cirq.InsertStrategy.NEW)

    def prepare(groups):
        model = StripMPS(groups, cap)
        model.evolve(circuit, schedule="by-cut")
        return model

    incoming = prepare(source)
    tick = perf_counter()
    certificate = certified_bonds(target, circuit, cap)
    if certificate is None:
        raise ArithmeticError("failed to certify the structured target layout")
    exact = prepare(target)
    replay_seconds = perf_counter() - tick
    if incoming.truncations or exact.truncations:
        raise ArithmeticError("unexpected loss despite rank bound")
    addresses = np.random.default_rng(414).integers(
        0, 1 << len(wires), size=1024, dtype=np.uint64
    )

    def phase(addr):
        bits = np.array([(addr >> i) & 1 for i in range(len(wires))]).T
        return np.exp(1j * (bits @ theta)) * (
            (-1.0) ** sum(bits[:, i] * bits[:, j] for i, j in edges)
        )

    zero = addresses & np.uint64((1 << len(wires)) - 1 - (1 << probe))
    analytical = (
        phase(zero) + np.where(addresses == zero, 1, -1) * phase(zero + (1 << probe))
    ) / np.sqrt(2.0 ** (len(wires) + 1))

    def check(state):
        observed = amplitudes(state, wires, addresses, left_is_q0=False)
        return float(np.max(abs(observed - analytical)) * 2.0 ** (len(wires) / 2))

    if max(check(incoming), check(exact)) > 1e-10:
        raise ArithmeticError("independent analytical amplitude check failed")
    runs = []
    for name, fn in [("wire exchange", regroup), ("row-by-row", convert)]:
        tick = perf_counter()
        trial, info = fn(incoming, target, cap)
        elapsed = perf_counter() - tick
        runs.append(
            dict(
                method=name,
                seconds=elapsed,
                squared_overlap=squared_overlap(trial, exact),
                scaled_max_amplitude_error=check(trial),
            )
        )
    return dict(
        qubits=len(wires),
        gates=sum(1 for _ in circuit.all_operations()),
        cap=cap,
        vertical_bridges_per_boundary=bridges,
        source_rank_bound=2**bridges,
        target_rank_bound=2**rows,
        replay_seconds=replay_seconds,
        certified_target_bonds=certificate,
        replay_scaled_max_amplitude_error=check(exact),
        conversions=runs,
        peak_bytes=peak_rss(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--worker", type=int, choices=(1, 3, 5))
    args = p.parse_args()
    if args.worker:
        result = run(args.worker)
    else:
        result = dict(
            runs=[
                guarded_worker(
                    [sys.executable, __file__, "--worker", str(n)], single_thread_env()
                )
                for n in (1, 3, 5)
            ]
        )
    print(json.dumps(result, indent=2, allow_nan=False))
