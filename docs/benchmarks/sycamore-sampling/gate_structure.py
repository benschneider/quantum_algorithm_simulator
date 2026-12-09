"""Inspect exact-compression candidates in the editor's Sycamore prefix."""
from collections import Counter
import json

import numpy as np

from amplitude_slicing import EDITOR, matrix, network


def report(label, spectra):
    spectra = np.asarray(spectra)
    ranks = Counter(np.count_nonzero(spectra > 1e-12, axis=1).tolist())
    print(f"{label}: ranks {dict(ranks)}, smallest singular value range "
          f"{spectra[:, -1].min():.6g} to {spectra[:, -1].max():.6g}")


def terminal_layer(circuit, depth):
    """Pull the zero-output bra back across singles and the final coupler layer."""
    steps = circuit["steps"][:depth]
    layer = max(i for i, ops in enumerate(steps) if any(len(o["qubits"]) == 2 for o in ops))
    bras = [np.array([1., 0.], dtype=complex) for _ in range(circuit["num_qubits"])]
    for ops in reversed(steps[layer + 1:]):
        for op in ops:
            q, = op["qubits"]
            bras[q] = bras[q] @ matrix(op)
    spectra = []
    for op in steps[layer]:
        a, b = op["qubits"]
        pair = np.kron(bras[a], bras[b]) @ matrix(op)
        spectra.append(np.linalg.svd(pair.reshape(2, 2), compute_uv=False))
    report(f"Step {depth}, layer {layer + 1} projected pairs", spectra)


if __name__ == "__main__":
    circuit = json.loads(EDITOR.read_text())
    for moment in circuit["steps"]:
        for op in moment:
            op["params"] = [float(np.float32(p)) for p in op["params"]]
    gates = [matrix(op) for ops in circuit["steps"][:45] for op in ops if op["id"] == "FSim"]
    for name, axes in [("wire split", (0, 2, 1, 3)), ("crossed split", (0, 3, 1, 2))]:
        report(name, [np.linalg.svd(g.reshape((2,) * 4).transpose(axes).reshape(4, 4),
                                    compute_uv=False) for g in gates])
    print("Nonzero matrix entries per fSim", dict(Counter(int(np.count_nonzero(g)) for g in gates)))
    full_gates = [matrix(op) for moment in circuit["steps"] for op in moment if op["id"] == "FSim"]
    parity_defects = [abs(np.linalg.det(g[np.ix_([0, 3], [0, 3])]) -
                          np.linalg.det(g[np.ix_([1, 2], [1, 2])])) for g in full_gates]
    print(f"Matchgate determinant mismatch, {len(full_gates)} fSims: "
          f"{min(parity_defects):.6g} to {max(parity_defects):.6g}")
    for step in (44, 45):
        terminal_layer(circuit, step)
        _, tensors, _ = network(circuit, step)
        support = Counter(int(np.count_nonzero(abs(t) > 1e-12)) for t in tensors if t.ndim == 4)
        print(f"Step {step}, entries above 1e-12 per fused four-leg tensor: {dict(support)}")
