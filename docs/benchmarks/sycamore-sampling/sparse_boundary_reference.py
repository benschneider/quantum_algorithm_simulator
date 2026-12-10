"""Verify selected words by pulling their bras back to a saved prefix tree."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

import cirq
import cotengra as ct
import numpy as np

from amplitude_slicing import EDITOR, MIB, dimensions, peak_rss_mib, tree_info
from edited_prefix_reference import decode_layers
from next_amplitude_cirq import prefix_tensors
from output_root import root_for_outputs


def pull_back(word, moments, limit=64):
    """Compute <word|suffix in the computational basis, retaining every nonzero."""
    row = {word: 1 + 0j}
    for moment in reversed(moments):
        for op in reversed(moment.operations):
            wires = [q.x for q in op.qubits]
            mask = sum(1 << q for q in wires)
            indices = [
                sum(((i >> j) & 1) << q for j, q in enumerate(reversed(wires)))
                for i in range(1 << len(wires))
            ]
            matrix = cirq.unitary(op)
            new_row = defaultdict(complex)
            for address, weight in row.items():
                i = sum(
                    ((address >> q) & 1) << j for j, q in enumerate(reversed(wires))
                )
                for bits, coefficient in zip(indices, matrix[i], strict=True):
                    if coefficient != 0:
                        new_row[address & ~mask | bits] += weight * coefficient
            row = {
                address: weight for address, weight in new_row.items() if weight != 0
            }
            if len(row) > limit:
                raise ValueError("Backward row exceeds its support limit")
    return row


def reference(plan_file, anchor, depth, words, *, plan_only=False, tensor_mib=64):
    start = monotonic()
    raw = EDITOR.read_bytes()
    plan = json.loads(plan_file.read_text())
    data = json.loads(raw)
    if not (
        sha256(raw).hexdigest() == plan["sha256"]
        and 1 <= anchor <= depth <= len(data["steps"])
    ):
        raise ValueError("Wrong circuit or prefix range")
    qubits = cirq.LineQubit.range(data["num_qubits"])
    if not words or any(w < 0 or w.bit_length() > len(qubits) for w in words):
        raise ValueError("Expected basis addresses within the register")
    layers = data["steps"][:depth]
    for layer in layers:
        for op in layer:
            op["params"] = [float(np.float32(p)) for p in op["params"]]
    moments = decode_layers(layers, qubits)
    rows = {w: pull_back(w, moments[anchor:]) for w in dict.fromkeys(words)}
    required = {k for coefficients in rows.values() for k in coefficients}
    first = min(required)
    free = [
        q for q in range(len(qubits)) if any((w ^ first) >> q & 1 for w in required)
    ]
    if len(free) > 12:
        raise ValueError("Reference output cube exceeds 4096 entries")
    inputs, arrays = prefix_tensors(
        qubits, moments[:anchor], layers[:anchor], first, free
    )
    counts = Counter(i for term in inputs for i in term)
    output = [
        ct.get_symbol(i) for i in sorted(i for i, count in counts.items() if count == 1)
    ]
    assert len(output) == len(free)
    inputs = [list(map(ct.get_symbol, term)) for term in inputs]
    fixed = [[i for i in term if i not in output] for term in inputs]
    tree = ct.ContractionTree.from_path(
        fixed, "", dimensions(fixed), ssa_path=plan["path"]
    )
    for i in plan["sliced_indices"]:
        tree.remove_ind_(ct.get_symbol(i))
    if tree_info(tree) != plan["sliced"]:
        raise ValueError("Saved tree does not match the Cirq prefix")
    closed = tree
    for extra in range(9):
        tree = root_for_outputs(closed, inputs, output, cap=tensor_mib * MIB)
        if tree is not None:
            break
        if extra == 8:
            raise ValueError("No root fits the tensor allowance")
        # Choose the next slice with the output legs present. Reuse this
        # internal cut in the scalar topology and reconsider the root.
        opened = root_for_outputs(closed, inputs, output, cap=float("inf"))
        sliced = opened.slice(target_slices=2, allow_outer=False, seed=31 + extra)
        new_cuts = set(sliced.sliced_inds) - set(closed.sliced_inds)
        if not new_cuts:
            raise ValueError("No internal cut found")
        for index in sorted(new_cuts):
            closed.remove_ind_(index)
    info = dict(
        depth=depth,
        anchor=anchor,
        needed=len(required),
        open_wires=free,
        tree=tree_info(tree),
    )
    if plan_only:
        return info
    if tree.contraction_cost() > 35_000_000_000:
        raise ValueError(f"Reference exceeds its work allowance: {info}")
    tensor = tree.contract(arrays, backend="numpy", autojit=False)
    values = {w: complex(tensor[tuple((w >> q) & 1 for q in free)]) for w in required}
    amplitudes = []
    for word in words:
        z = sum(weight * values[k] for k, weight in rows[word].items())
        amplitudes.append([word, z.real, z.imag])
    return dict(
        **info,
        amplitudes=amplitudes,
        peak_mib=peak_rss_mib(),
        seconds=monotonic() - start,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("anchor", type=int)
    parser.add_argument("depth", type=int)
    parser.add_argument("words", nargs="+", type=lambda x: int(x, 0))
    parser.add_argument("--plan-only", action="store_true")
    parser.add_argument("--tensor-mib", type=int, choices=(64, 128, 320), default=64)
    args = parser.parse_args()
    print(
        json.dumps(
            reference(
                args.plan,
                args.anchor,
                args.depth,
                args.words,
                plan_only=args.plan_only,
                tensor_mib=args.tensor_mib,
            ),
            allow_nan=False,
        )
    )
