"""Reference batches from raw Cirq gates at the Rust editor's input precision."""

import argparse
from itertools import product
import json

import cirq
import cotengra as ct
import numpy as np

from amplitude_slicing import EDITOR
from edited_prefix_reference import components, decode_layers


def reference(depth, variable, base, *, partition=False):
    data = json.loads(EDITOR.read_text())
    wires = cirq.LineQubit.range(data["num_qubits"])
    if not 1 <= depth <= len(data["steps"]):
        raise ValueError("Depth must select a nonempty prefix of the fixture")
    if not 0 <= base < 1 << len(wires):
        raise ValueError("Base address exceeds the register")
    if len(set(variable)) != len(variable) or any(
        q < 0 or q >= len(wires) for q in variable
    ):
        raise ValueError("Output wires must be distinct and in range")
    max_bytes = 64 << 20
    if 16 << len(variable) >= max_bytes:
        raise ValueError("Requested output exceeds the reference memory allowance")
    layers = data["steps"][:depth]
    for layer in layers:
        for gate in layer:
            gate["params"] = [float(np.float32(p)) for p in gate["params"]]
    moments = decode_layers(layers, wires)
    # Simulate each small connected piece of a time window with Cirq.
    # Join its outgoing wire indices to the following window.
    terms, arrays = [], []
    previous = [None] * len(wires)
    start = 0
    while start < len(moments):
        end = start + 1
        while (
            end < len(moments)
            and max(map(len, components(wires, moments[start : end + 1]))) <= 3
        ):
            end += 1
        window = moments[start:end]
        for group in components(wires, window):
            ops = [op for m in window for op in m if op.qubits[0] in group]
            if not ops:
                continue
            n = len(group)
            unitary = (
                cirq.Circuit(ops).unitary(qubit_order=group).reshape((2,) * (2 * n))
            )
            outgoing = [(end, q.x) for q in group]
            incoming = [previous[q.x] for q in group]
            terms.append(outgoing + [edge for edge in incoming if edge is not None])
            arrays.append(
                unitary[
                    (slice(None),) * n
                    + tuple(0 if edge is None else slice(None) for edge in incoming)
                ]
            )
            for q, edge in zip(group, outgoing, strict=True):
                previous[q.x] = edge
        start = end
    out = [previous[q] for q in variable]
    for w, label in enumerate(previous):
        if w not in variable:
            terms.append([label])
            arrays.append(np.eye(2)[(base >> w) & 1])
    if partition:
        optimizer = ct.HyperOptimizer(
            methods=["kahypar"],
            max_repeats=16,
            seed=311,
            parallel=False,
            optlib="random",
            minimize="flops",
            on_trial_error="raise",
        )
    else:
        optimizer = ct.RandomGreedyOptimizer(
            max_repeats=32, seed=19, parallel=False, accel=False
        )
    tree = ct.array_contract_tree(
        terms,
        output=out,
        optimize=optimizer,
        size_dict={k: 2 for term in terms for k in term},
    )
    while 16 * tree.peak_size() > max_bytes:
        old_slices = tree.nslices
        # cotengra requests an additional factor in slice count at each call.
        tree.slice_(target_slices=2, allow_outer=False, seed=17)
        if tree.nslices <= old_slices or tree.contraction_cost() > 20e9:
            raise ValueError("Reference exceeds slicing allowance")
    if tree.contraction_cost() > 20e9:
        raise ValueError("Reference exceeds work allowance")
    values = tree.contract(arrays, backend="numpy", autojit=False)
    fixed = base & ~sum(1 << w for w in variable)
    for bits in product(range(2), repeat=len(variable)):
        word = fixed | sum(b << w for b, w in zip(bits, variable, strict=True))
        z = complex(values[bits])
        yield [depth, word, z.real, z.imag]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("depth", type=int)
    parser.add_argument("wires", type=int, nargs="+")
    parser.add_argument("--base", type=lambda x: int(x, 0), default=0x12ADFB4480DB3)
    parser.add_argument(
        "--partition", action="store_true", help="Search partitions for deeper prefixes"
    )
    args = parser.parse_args()
    rows = reference(args.depth, args.wires, args.base, partition=args.partition)
    print(json.dumps(list(rows), allow_nan=False))
