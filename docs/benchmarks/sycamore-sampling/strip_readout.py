"""Compare evolution caps at the same final strip sampling capacity."""
import argparse
import json
from pathlib import Path
import resource
import sys
import time

import cirq
import numpy as np

from approx_sample import dense_state
from depth_reference import load_circuit
from strip_mps import StripMPS


def metrics(reference, state):
    np.testing.assert_allclose(np.linalg.norm(state), 1., atol=1e-11, rtol=0)
    return dict(squared_overlap=float(abs(np.vdot(reference, state))**2),
                expected_xeb=float(len(state) * ((abs(reference)**2) @ (abs(state)**2)) - 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('--cap', type=int, required=True, choices=(32, 64, 128, 192, 256))
    parser.add_argument("--kernel", choices=("expanded", "reduced"), default="expanded")
    parser.add_argument("--adaptive-bonds", action="store_true")
    parser.add_argument("--moments", type=int, choices=range(1, 82), default=81, metavar="N")
    parser.add_argument("--schedule", choices=("source", "by-cut", "paired", "cost-paired", "rank-paired"), default="source")
    parser.add_argument("--origin", type=int, nargs=2, default=(3, 3), metavar=("ROW", "COL"),
                        help="top-left wire of a complete 4 by 5 patch")
    args = parser.parse_args()
    wires, moments = load_circuit(args.source)
    row, col = args.origin
    patch = [w for w in wires if row <= w.row < row + 4 and col <= w.col < col + 5]
    if len(patch) != 20:
        parser.error("the selected rectangle must contain all 20 wires")
    groups = [[w for w in patch if w.col == c] for c in range(col, col + 5)]
    interior = set(patch)
    circuit = cirq.Circuit(cirq.Moment(op for op in m if interior.issuperset(op.qubits)) for m in moments[:args.moments])
    start = time.monotonic()
    plan = None
    if args.adaptive_bonds:
        from strip_budget import pilot_plan
        plan = pilot_plan(groups, circuit, args.cap)
    ranks = plan["ranks"] if plan else None
    model = StripMPS(groups, max(ranks) if plan else args.cap, kernel=args.kernel, bond_caps=ranks)
    model.evolve(circuit, schedule=args.schedule)
    elapsed = time.monotonic() - start
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    before_storage = model.storage_bytes
    before = dense_state(model.to_chain(patch))
    start = time.monotonic()
    model.round_bonds(32)
    round_seconds = time.monotonic() - start
    assert max(t.shape[-1] for t in model.a) <= 32
    after = dense_state(model.to_chain(patch))
    exact = cirq.Simulator(dtype=np.complex128).simulate(circuit, qubit_order=patch).final_state_vector
    if args.cap == 256 and not plan:
        np.testing.assert_allclose(before, exact, atol=1e-12, rtol=0)
    report = dict(kernel=args.kernel, evolution_cap=args.cap, readout_cap=32, evolution_seconds=elapsed,
                  readout_compression_seconds=round_seconds, evolution_tensor_bytes=before_storage,
                  readout_tensor_bytes=model.storage_bytes,
                  process_peak_through_evolution_bytes=rss if sys.platform == "darwin" else rss * 1024,
                  before_compression=metrics(exact, before), after_compression=metrics(exact, after))
    report["patch_origin"] = [row, col]
    report["moments"] = len(circuit)
    report["max_abs_amplitude_error_before_compression"] = float(np.max(abs(before - exact)))
    report["schedule"] = args.schedule
    report["cross_strip_splits"] = model.splits
    if plan:
        report["bond_allocation"] = plan
        assert before_storage <= plan["uniform_payload_budget"]
    print(json.dumps(report, allow_nan=False))


if __name__ == '__main__':
    main()
