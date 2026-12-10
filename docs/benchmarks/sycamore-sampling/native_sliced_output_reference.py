"""Independent complex amplitudes from the editor fixture using Cirq and Quimb."""

import argparse
from itertools import product
import json

import cirq
from cirq.contrib.quimb import circuit_to_tensors
import cotengra as ctg
import numpy as np
import quimb.tensor as qtn

from amplitude_reference import peak_bytes
from amplitude_slicing import EDITOR
from edited_prefix_reference import decode_layers


def reference(depth, variable, base, max_work=20_000_000_000):
    data = json.loads(EDITOR.read_bytes())
    wires = cirq.LineQubit.range(data["num_qubits"])
    if max_work <= 0:
        raise ValueError("Work allowance must be positive")
    if not 1 <= depth <= len(data["steps"]) or not 0 <= base < 1 << len(wires):
        raise ValueError("Depth or base address outside the fixture")
    if not 1 <= len(variable) <= 8 or len(set(variable)) != len(variable):
        raise ValueError("Supply one to eight distinct output wires")
    if any(not 0 <= w < len(wires) for w in variable):
        raise ValueError("Output wire outside the register")
    layers = data["steps"][:depth]
    for layer in layers:
        for gate in layer:
            gate["params"] = [float(np.float32(p)) for p in gate["params"]]
    moments = decode_layers(layers, wires)
    tensors, ends, _ = circuit_to_tensors(cirq.Circuit(moments), wires)
    labels = [f"i{ends[q]}_q{q}" for q in wires]
    output = [labels[w] for w in variable]
    for w, label in enumerate(labels):
        if w not in variable:
            bra = np.array([0., 1.]) if (base >> w) & 1 else np.array([1., 0.])
            tensors.append(qtn.Tensor(bra, inds=(label,)))
    network = qtn.TensorNetwork(tensors)
    network.full_simplify_(output_inds=output, atol=0.)
    optimizer = ctg.HyperOptimizer(
        methods=["kahypar"], max_repeats=18, parallel=False, optlib="random",
        seed=19, minimize="flops", on_trial_error="raise",
    )
    tree = network.contraction_tree(output_inds=output, optimize=optimizer)
    tree.subtree_reconfigure_(maxiter=128, subtree_size=8, seed=657)
    while tree.peak_size() * 16 > 64 << 20:
        previous = tree.nslices
        tree.slice_(target_slices=2, seed=7232, allow_outer=False)
        if tree.nslices <= previous:
            return {"depth": depth, "declined": "slicing allowance"}
    result = {"depth": depth, "slices": tree.nslices, "work": int(tree.contraction_cost())}
    if result["work"] > max_work:
        return {**result, "declined": "work allowance"}
    values = network.contract(all, output_inds=output, optimize=tree).data
    fixed = base & ~sum(1 << w for w in variable)
    rows = []
    for bits in product(range(2), repeat=len(variable)):
        word = fixed | sum(b << w for b, w in zip(bits, variable, strict=True))
        z = complex(values[bits])
        rows.append([word, z.real, z.imag])
    return {**result, "amplitudes": sorted(rows), "peak_rss_bytes": peak_bytes()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("depth", type=int)
    parser.add_argument("wires", nargs="+", type=int)
    parser.add_argument("--base", type=lambda x: int(x, 0), default=0)
    parser.add_argument("--max-work", type=int, default=20_000_000_000)
    args = parser.parse_args()
    print(json.dumps(reference(args.depth, args.wires, args.base, args.max_work), allow_nan=False))
