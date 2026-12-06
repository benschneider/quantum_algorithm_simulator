"""Diagnostic cost of Pauli readout in the six-orbital common-frame spin basis."""

from pathlib import Path
import sys
from itertools import product
import numpy as np
from manganese_spectrum import STATES, block, spin_basis


def count(m):
    # Subtract a scalar reference and use the same +1 padding as minimize_tree.
    d = len(m)
    q = (d - 1).bit_length()
    h = np.eye(1 << q)
    h[:d, :d] = m - m[0, 0] * np.eye(d)
    p = [
        np.eye(2),
        np.array([[0, 1], [1, 0]]),
        np.array([[0, -1j], [1j, 0]]),
        np.diag([1, -1]),
    ]
    reconstructed = np.zeros_like(h, dtype=complex)
    strings = []
    for word in product(range(4), repeat=q):
        mat = np.array([[1.0]])
        for i in word:
            mat = np.kron(mat, p[i])
        coef = np.vdot(mat, h) / len(h)
        if abs(coef) > 1e-12:
            reconstructed += coef * mat
            if any(word):
                strings.append(word)
    error = np.linalg.norm(reconstructed - h)
    assert error < 1e-10
    settings = []
    for word in sorted(strings, key=lambda w: w.count(0)):
        for setting in settings:
            if all(a == 0 or b == 0 or a == b for a, b in zip(word, setting)):
                setting[:] = [a or b for a, b in zip(word, setting)]
                break
        else:
            settings.append(list(word))
    return d, q, len(strings), sum(0 not in w for w in strings), len(settings), error


if __name__ == "__main__":
    with np.load(Path(sys.argv[1]) / "def2-tzvpd-anion-6.npz") as z:
        print(
            "state,dimension,qubits,nonidentity_terms,full_weight_terms,greedy_settings,reconstruction_frobenius_hartree"
        )
        for name, (_, _, sym) in STATES.items():
            na, nb = map(int, z["nelec"])
            ne = na - int(name != "anion"), nb
            addr, m, _, _ = block(6, sym, z["h"], z["eri"], ne)
            t = spin_basis(addr, 6, ne)
            m = t.T @ m @ t
            order = np.argsort(m.diagonal(), kind="stable")
            print(name, *count(m[np.ix_(order, order)]), sep=",")
