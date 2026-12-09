"""Sample the hash-pinned full Sycamore circuit through a capped canonical MPS.

Example (one BLAS worker, chunked generation):
  VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    python approx_sample.py SOURCE.py --output /tmp/qs-syc-mps32-1m-shots.txt
The output is q0-first ASCII with LF, one measurement per line.
"""
import argparse
import hashlib
import json
import os
import platform
import resource
import sys
import time
from pathlib import Path

import cirq
import numpy as np

from depth_reference import DIGEST, load_circuit
from mps_routing import routing_moves


SWAP = cirq.unitary(cirq.SWAP)


class Chain:
    """Mixed-canonical tensors with an explicit logical wire at each site."""

    def __init__(self, n, cap, routing="restore"):
        if routing not in ("restore", "retain", "planned"):
            raise ValueError(f"unknown routing mode {routing}")
        self.routing = routing
        self.wire_at = list(range(n))
        self.site_of = list(range(n))
        self.a = [np.array([1., 0.], dtype=np.complex128).reshape(1, 2, 1) for _ in range(n)]
        self.center = 0
        self.cap = cap
        self.routing_swaps = 0
        self.max_discarded_weight = 0.0
        self.truncations_above_1e_14 = 0

    def move_center(self, target):
        while self.center < target:
            i = self.center
            l, _, r = self.a[i].shape
            q, gauge = np.linalg.qr(self.a[i].reshape(2 * l, r))
            self.a[i] = q.reshape(l, 2, -1)
            self.a[i + 1] = np.tensordot(gauge, self.a[i + 1], axes=(1, 0))
            self.center += 1
        while self.center > target:
            i = self.center
            l, _, r = self.a[i].shape
            q, gauge = np.linalg.qr(self.a[i].reshape(l, 2 * r).T)
            self.a[i] = q.T.reshape(-1, 2, r)
            self.a[i - 1] = self.a[i - 1] @ gauge.T
            self.center -= 1

    def adjacent(self, i, gate, *, on_loss=None):
        self.move_center(i)
        l = self.a[i].shape[0]
        r = self.a[i + 1].shape[-1]
        pair = np.tensordot(self.a[i], self.a[i + 1], axes=(-1, 0))
        pair = np.einsum("abcd,lcdr->labr", gate.reshape(2, 2, 2, 2), pair)
        u, s, vh = np.linalg.svd(pair.reshape(2 * l, 2 * r), full_matrices=False)
        kept = min(self.cap, len(s))
        weight = float(s[kept:] @ s[kept:])
        if on_loss is not None:
            on_loss(weight / float(s @ s))
        self.max_discarded_weight = max(self.max_discarded_weight, weight)
        self.truncations_above_1e_14 += int(weight > 1e-14)
        self.a[i] = u[:, :kept].reshape(l, 2, kept)
        normalized = s[:kept] / np.linalg.norm(s[:kept])
        self.a[i + 1] = (normalized[:, None] * vh[:kept]).reshape(kept, 2, r)
        self.center = i + 1

    def exchange_labels(self, k):
        left, right = self.wire_at[k:k + 2]
        self.wire_at[k:k + 2] = right, left
        self.site_of[left], self.site_of[right] = k + 1, k

    def apply(self, wires, gate, move=None):
        sites = [self.site_of[w] for w in wires]
        if len(sites) == 1:
            i, = sites
            self.a[i] = np.einsum("ab,lbr->lar", gate, self.a[i])
            return
        i, j = sites
        if i > j:
            gate = SWAP @ gate @ SWAP
            i, j = j, i
        meeting, flip = move if move is not None else (j - 1, False)
        assert i <= meeting < j
        for k in range(i, meeting):
            self.adjacent(k, SWAP)
            if self.routing != "restore":
                self.exchange_labels(k)
        for k in range(j - 1, meeting, -1):
            self.adjacent(k, SWAP)
            self.exchange_labels(k)
        self.routing_swaps += j - i - 1
        self.adjacent(meeting, SWAP @ gate if flip else gate)
        if flip:
            self.exchange_labels(meeting)
        if self.routing == "restore":
            for k in reversed(range(i, j - 1)):
                self.adjacent(k, SWAP)
            self.routing_swaps += j - i - 1

    def evolve(self, wires, moments):
        index = {q: i for i, q in enumerate(wires)}
        moves = None
        if self.routing == "planned":
            moments = list(moments)
            previous_swaps = self.routing_swaps
            pairs = [tuple(index[q] for q in op.qubits) for m in moments for op in m
                     if len(op.qubits) == 2]
            schedule, cost = routing_moves(self.wire_at, pairs)
            moves = iter(schedule)
        counts = [0, 0]
        for moment in moments:
            for op in moment:
                counts[len(op.qubits) - 1] += 1
                move = next(moves) if moves is not None and len(op.qubits) == 2 else None
                self.apply([index[q] for q in op.qubits], cirq.unitary(op), move)
        if moves is not None:
            assert self.routing_swaps - previous_swaps == cost
        self.move_center(0)
        return counts


def draws(chain, rng, count):
    """Use right-canonical suffixes to get both conditional probabilities per shot."""
    n = len(chain.a)
    rows = np.arange(count)
    prefix = np.ones((count, 1), dtype=np.complex128)
    out = np.full((count, n + 1), ord("\n"), dtype=np.uint8)
    for site, tensor in enumerate(chain.a):
        l, _, r = tensor.shape
        branches = (prefix @ tensor.reshape(l, 2 * r)).reshape(count, 2, r)
        weights = np.einsum("sbr,sbr->sb", branches.real, branches.real)
        weights += np.einsum("sbr,sbr->sb", branches.imag, branches.imag)
        p0 = weights[:, 0] / weights.sum(axis=1)
        if not np.isfinite(p0).all():
            raise ArithmeticError("nonfinite conditional probability")
        bit = (rng.random(count) >= p0).astype(np.uint8)
        prefix = branches[rows, bit] / np.sqrt(weights[rows, bit, None])
        out[:, chain.wire_at[site]] = ord("0") + bit
    return out


def dense_state(chain):
    dense = np.ones((1, 1), dtype=np.complex128)
    for tensor in chain.a:
        dense = np.tensordot(dense, tensor, axes=(-1, 0)).reshape(-1, tensor.shape[-1])
    return logical_order(chain, dense)


def logical_order(chain, values):
    return values.reshape((2,) * len(chain.a)).transpose(chain.site_of).ravel()


def validate(wires, moments, routing="restore"):
    # Shared source gates on eight wires, plus asymmetrically ordered, distant gates.
    wires = wires[:8]
    ops = [op for m in moments for op in m if set(op.qubits) <= set(wires)]
    ops.extend([cirq.CNOT(wires[-1], wires[0]), cirq.CZ(wires[1], wires[-1])])
    circuit = cirq.Circuit(cirq.Moment(op) for op in ops)
    exact = cirq.Simulator(dtype=np.complex128).simulate(circuit, qubit_order=wires).final_state_vector
    report = {}
    for cap in [16, 2]:
        chain = Chain(len(wires), cap, routing)
        chain.evolve(wires, circuit)
        state = dense_state(chain)
        if cap == 16:
            np.testing.assert_allclose(state, exact, atol=1e-12, rtol=0)
        # Verify every sequential probability against direct contracted amplitudes,
        # including for the deliberately truncated cap-2 state.
        prefix = np.ones((1, 1), dtype=np.complex128)
        probabilities = np.ones(1)
        for tensor in chain.a:
            branches = (prefix @ tensor.reshape(len(tensor), -1)).reshape(len(prefix), 2, -1)
            weights = np.sum(np.abs(branches) ** 2, axis=2)
            probabilities = (probabilities[:, None] * weights / weights.sum(axis=1, keepdims=True)).ravel()
            prefix = (branches / np.sqrt(weights[:, :, None])).reshape(-1, tensor.shape[-1])
        probabilities = logical_order(chain, probabilities)
        np.testing.assert_allclose(probabilities, np.abs(state)**2, atol=1e-12, rtol=0)
        batch = draws(chain, np.random.default_rng(98765), 32768)
        integer = (batch[:, :-1] - ord("0")) @ (1 << np.arange(len(wires) - 1, -1, -1))
        counts = np.bincount(integer, minlength=2**len(wires))
        residual = float(np.max(abs(counts / len(batch) - probabilities)))
        if residual > 0.006:
            raise ValueError(f"sample frequency failed the fixed-seed control: {residual}")
        report[str(cap)] = {
            "max_abs_complex_amplitude_error_vs_cirq": float(np.max(abs(state - exact))),
            "max_abs_conditional_joint_error_vs_contracted_state": float(np.max(abs(probabilities - abs(state)**2))),
            "max_abs_frequency_error_32768_shots_vs_contracted_state": residual,
        }
    return {"eight_wire_routing_and_sampling_control": report}


def reduced_xeb(wires, moments, routing="restore", width=14, caps=(2, 8, 32)):
    # Keep exactly the operations entirely contained in the requested wires.
    # This is a different circuit, with the original 81-moment time axis.
    wires = wires[:width]
    interior = set(wires)
    circuit = cirq.Circuit(cirq.Moment(op for op in m if set(op.qubits) <= interior) for m in moments)
    exact = cirq.Simulator(dtype=np.complex128).simulate(circuit, qubit_order=wires).final_state_vector
    p = np.abs(exact) ** 2
    runs = []
    for cap in caps:
        chain = Chain(len(wires), cap, routing)
        counts = chain.evolve(wires, circuit)
        state = dense_state(chain)
        q = np.abs(state) ** 2
        np.testing.assert_allclose(q.sum(), 1., atol=1e-12, rtol=0)
        runs.append({"bond_cap": cap, "routing_swaps": chain.routing_swaps, "truncations_above_1e_14": chain.truncations_above_1e_14,
                     "total_variation": float(0.5 * np.abs(p - q).sum()),
                     "expected_linear_xeb": float(len(p) * (p @ q) - 1),
                     "pure_state_overlap_squared": float(abs(np.vdot(exact, state))**2)})
    return {"wires": len(wires), "moments": len(circuit), "one_wire_gates": counts[0],
            "two_wire_gates": counts[1], "ideal_self_linear_xeb": float(len(p) * (p @ p) - 1),
            "approximation_results": runs}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument("--validate", action="store_true")
    p.add_argument("--routing", choices=("restore", "retain", "planned"), default="restore")
    p.add_argument("--cap", type=int, default=32)
    p.add_argument("--seed", type=int, default=20261209)
    p.add_argument("--shots", type=int, default=1000000)
    p.add_argument("--batch", type=int, default=4096)
    args = p.parse_args()
    if min(args.cap, args.shots, args.batch) < 1 or not (args.output or args.validate):
        p.error("positive sizes and --output or --validate required")
    start = time.monotonic()
    wires, moments = load_circuit(args.source)
    if args.validate:
        checks = validate(wires, moments, args.routing)
        checks["fourteen_wire_induced_20_cycle_xeb_control"] = reduced_xeb(wires, moments, args.routing)
        print(json.dumps(checks, indent=2), file=sys.stderr if args.output else sys.stdout)
    if not args.output:
        return
    chain = Chain(len(wires), args.cap, args.routing)
    counts = chain.evolve(wires, moments)
    prepared = time.monotonic()
    digest = hashlib.sha256()
    rng = np.random.Generator(np.random.PCG64(args.seed))
    with args.output.open("xb") as out:
        for offset in range(0, args.shots, args.batch):
            block = draws(chain, rng, min(args.batch, args.shots - offset)).tobytes()
            digest.update(block)
            out.write(block)
    end = time.monotonic()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps({
        "source_sha256": DIGEST, "qubits": len(wires), "moments": len(moments),
        "input_one_wire_gates": counts[0], "input_two_wire_gates": counts[1],
        "bond_cap": args.cap, "max_final_bond": max(a.shape[0] for a in chain.a),
        "routing": args.routing, "routing_swaps": chain.routing_swaps,
        "truncations_above_1e_14_discarded_weight": chain.truncations_above_1e_14,
        "max_single_split_discarded_weight": chain.max_discarded_weight,
        "shots": args.shots, "seed": args.seed, "rng": "PCG64", "batch": args.batch,
        "shot_file_bytes": args.output.stat().st_size, "shots_sha256_q0_first_lf": digest.hexdigest(),
        "source_load_and_prepare_seconds": prepared - start, "sampling_and_write_seconds": end - prepared,
        "peak_process_rss_bytes": rss if sys.platform == "darwin" else rss * 1024,
        "python": platform.python_version(), "numpy": np.__version__, "cirq": cirq.__version__,
        "platform": platform.platform(),
        "thread_env": {k: os.environ.get(k) for k in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")},
        "linear_xeb_against_ideal": None,
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
