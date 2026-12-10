"""Exact single-wire P(1) by contracting a causal cone with its conjugate."""

import argparse
import itertools
import json
import resource
import sys
from pathlib import Path
from time import perf_counter

import cirq
import cotengra as ct
import numpy as np

from depth_reference import DIGEST, load_circuit


def cone(prefix, target):
    return cone_for(prefix, [target])


def cone_for(prefix, targets):
    active = set(targets)
    selected = []
    for layer in reversed(prefix):
        gates = [op for op in layer if not active.isdisjoint(op.qubits)]
        active.update(q for op in gates for q in op.qubits)
        selected.append(gates)
    return sorted(active), [op for layer in reversed(selected) for op in layer]


def network(wires, gates, target):
    tensors, labels, _ = output_network(wires, gates, [target], [1])
    return tensors, labels


def output_network(wires, gates, targets, outcomes=None):
    """Leave measured bits open, or fix them to an outcome in target order."""
    # Each wire's first incoming index has fixed value 0. Fuse its single-wire
    # gates into the next pair gate, or into the measured projector at the end.
    serial = itertools.count()
    end = {}
    single = {q: np.eye(2, dtype=complex) for q in wires}
    tensors, labels = [], []
    for op in gates:
        u = cirq.unitary(op)
        if len(op.qubits) == 1:
            (q,) = op.qubits
            single[q] = u @ single[q]
            continue
        a, b = op.qubits
        t = (u @ np.kron(single[a], single[b])).reshape(2, 2, 2, 2)
        incoming = [end.get(w) for w in (a, b)]
        t = t[:, :, *(slice(None) if i is not None else 0 for i in incoming)]
        end[a], end[b] = next(serial), next(serial)
        labels.append([end[a], end[b], *(i for i in incoming if i is not None)])
        tensors.append(t)
        single[a] = single[b] = np.eye(2, dtype=complex)
    # A local unitary on a traced output cancels its adjoint. Equal indices on
    # the two copies implement the trace without allocating an identity tensor.
    traced = {index for q, index in end.items() if q not in targets}
    bra = {
        i: i if i in traced else next(serial)
        for i in sorted({i for row in labels for i in row})
    }
    tensors += [t.conj() for t in tensors]
    labels += [[bra[i] for i in row] for row in labels]
    output = []
    for j, q in enumerate(targets):
        axes = []
        if q in end:
            t = np.einsum("xi,xj->xij", single[q], single[q].conj())
            axes = [end[q], bra[end[q]]]
        else:
            t = abs(single[q][:, 0]) ** 2
        if outcomes is None:
            axis = next(serial)
            output.append(axis)
            labels.append([axis, *axes])
            tensors.append(t)
        else:
            labels.append(axes)
            tensors.append(t[outcomes[j]])
    return tensors, labels, output


def contract(wires, gates, target, budget_bytes, max_work):
    start = perf_counter()
    tensors, labels = network(wires, gates, target)
    if len(tensors) == 1:
        return dict(p1=float(tensors[0]), tree_peak_bytes=16, terms=1, slices=1)
    sizes = {i: 2 for row in labels for i in row}
    tree = ct.array_contract_tree(
        labels,
        [],
        sizes,
        optimize=ct.RandomGreedyOptimizer(
            max_repeats=24, seed=311, parallel=False, accel=False
        ),
    )
    while tree.peak_size() * 16 > budget_bytes and tree.contraction_cost() <= max_work:
        prev = tree.nslices
        tree.slice_(target_slices=2 * prev, seed=19)
        if tree.nslices == prev:
            break
    planned = perf_counter()
    peak = int(tree.peak_size() * 16)
    work = int(tree.contraction_cost())
    report = dict(
        tree_peak_bytes=peak,
        terms=work,
        slices=int(tree.nslices),
        plan_seconds=planned - start,
    )
    if peak <= budget_bytes and work <= max_work:
        z = complex(tree.contract(tensors))
        if abs(z.imag) > 1e-9 or not 0 <= z.real <= 1:
            raise AssertionError(f"Invalid marginal {z}")
        report.update(p1=z.real, contract_seconds=perf_counter() - planned)
    return report


def dense(wires, gates, target):
    c = cirq.Circuit(gates)
    s = cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
    psi = s.simulate(c, qubit_order=wires).final_state_vector
    return float(
        np.linalg.norm(psi.reshape((2,) * len(wires)).take(1, axis=wires.index(target)))
        ** 2
    )


def closed_control(wires, gates, target, *, refine=False):
    # Independent observable encoding. Replay raw source gates forward, insert
    # Z, then reverse and invert the gates, contracting <0|U† Z U|0>.
    tensors, labels, end = [], [], {}
    serial = itertools.count()
    targets = target if isinstance(target, (list, tuple)) else [target]
    for op in [*gates, *(cirq.Z(q) for q in targets), *cirq.inverse(gates)]:
        output = [next(serial) for _ in op.qubits]
        inputs = [end.get(q) for q in op.qubits]
        tensor = cirq.unitary(op).reshape((2,) * (2 * len(inputs)))
        tensor = tensor[
            tuple(
                [slice(None)] * len(output)
                + [slice(None) if k is not None else 0 for k in inputs]
            )
        ]
        tensors.append(tensor)
        labels.append(output + [k for k in inputs if k is not None])
        end.update(zip(op.qubits, output, strict=True))
    if set(end) != set(wires):
        raise ValueError("incomplete observable control")
    outputs = set(end.values())
    for i, row in enumerate(labels):
        tensors[i] = tensors[i][tuple(0 if k in outputs else slice(None) for k in row)]
        labels[i] = [k for k in row if k not in outputs]
    tree = ct.array_contract_tree(
        labels,
        [],
        {i: 2 for row in labels for i in row},
        optimize=ct.RandomGreedyOptimizer(
            max_repeats=16, seed=318, parallel=False, accel=False
        ),
    )
    limit = 8_000_000_000 if refine else 100_000_000
    memory_limit = (256 if refine else 64) << 20
    if refine:
        for j in range(12):
            tree.subtree_reconfigure_(subtree_size=8, maxiter=128, seed=709 + j)
            if (
                tree.peak_size() * 16 <= memory_limit
                and tree.contraction_cost() <= limit
            ):
                break
            tree.slice_(target_slices=2, max_repeats=8, seed=709 + j)
    peak = int(tree.peak_size()) * 16
    work = int(tree.contraction_cost())
    report = dict(tree_bytes=peak, terms=work)
    if peak <= memory_limit and work <= limit:
        z = complex(tree.contract(tensors))
        if abs(z.imag) > 1e-10:
            raise ValueError("expectation is not real")
        report["p1"] = (1 - z.real) / 2
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--tensor-bytes", type=int, default=1 << 20)
    p.add_argument("--max-work", type=int, default=25_000_000)
    args = p.parse_args()
    ws, moments = load_circuit(args.source)
    cases = {(t, q, False) for t in range(41, 49) for q in (27, 28)}
    cases.update((43, q, False) for q in range(len(ws)))
    cases.update((t, 52, False) for t in (49, 51, 53, 55, 57, 58, 59, 81))
    cases.add((43, 27, True))
    rows = []
    for t, q, edit in sorted(cases):
        w, g = cone(moments[:t], ws[q])
        row = dict(
            step=t,
            wire=q,
            cone_wires=len(w),
            cone_gates=len(g),
            dense_vector_bytes=16 * (1 << len(w)),
        )
        if edit:
            # Match by operands since disjoint gates may be serialized in either order.
            op = moments[34].operation_at(ws[27])
            assert op in g and op.qubits == (ws[18], ws[27])
            gate = cirq.FSimGate(theta=op.gate.theta + 0.19, phi=op.gate.phi)
            g = [gate.on(*op.qubits) if x is op else x for x in g]
            row["edit"] = "step 35 fSim(18,27) theta += 0.19"
        row.update(contract(w, g, ws[q], args.tensor_bytes, args.max_work))
        if "p1" in row:
            if len(w) <= 20:
                row["dense_p1"] = dense(w, g, ws[q])
                if abs(row["dense_p1"] - row["p1"]) > 1e-10:
                    raise AssertionError(row)
            else:
                row["closed_control"] = closed_control(w, g, ws[q])
                reference = row["closed_control"].get("p1")
                if reference is not None and abs(reference - row["p1"]) > 1e-10:
                    raise AssertionError(row)
        rows.append(row)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(
        json.dumps(
            dict(
                source_sha256=DIGEST,
                requested_tensor_budget_bytes=args.tensor_bytes,
                max_work=args.max_work,
                dense_check_max_wires=20,
                process_peak_rss_bytes=rss if sys.platform == "darwin" else 1024 * rss,
                rows=rows,
            ),
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
