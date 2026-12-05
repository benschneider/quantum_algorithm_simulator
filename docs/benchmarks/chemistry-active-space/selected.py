"""Measure the determinant budget needed to improve a Quantsim pair-state trial."""

import numpy as np
from pyscf import fci
from scipy.linalg import eigh


def sweep(writer, n, spacing, h, eri, trial, nuclear, fci_energy, string_parity):
    # Materialize the small reference Hamiltonian so both selection rules see
    # identical coefficients. This probe measures accuracy versus basis size.
    rows, matrix = fci.direct_spin1.pspace(h, eri, n, (n // 2, n // 2), np=trial.size)
    assert np.array_equal(rows, np.arange(trial.size))
    size = len(trial)
    left, right = np.triu_indices(size, k=1)
    a, b = left * size + right, right * size + left
    diagonal = matrix.diagonal()
    allowed = string_parity[left] == string_parity[right]
    parity = np.outer(string_parity, string_parity).ravel()
    assert np.max(np.abs(matrix[np.ix_(parity > 0, parity < 0)])) < 1e-10
    sector_size = np.count_nonzero(parity > 0)
    for rule in ("residual", "diagonal"):
        selected = np.arange(size) * (size + 1)
        available = allowed.copy()
        state = trial.diagonal().copy()
        previous = float("inf")
        while True:
            image = matrix[:, selected] @ state
            energy = float(image[selected] @ state) + nuclear
            assert fci_energy - 1e-9 <= energy <= previous + 1e-9
            writer.writerow([n, spacing, rule, len(selected), sector_size, trial.size, energy, energy - fci_energy])
            if len(selected) == sector_size:
                assert abs(energy - fci_energy) < 1e-9
                break
            # Always admit both alpha/beta partners of a broken-pair configuration.
            score = np.hypot(image[a], image[b]) if rule == "residual" else -(diagonal[a] + diagonal[b])
            candidates = np.flatnonzero(available)
            best = candidates[np.argsort(-score[candidates], kind="stable")[:size // 2]]
            available[best] = False
            selected = np.concatenate((selected, a[best], b[best]))
            _, vectors = eigh(matrix[np.ix_(selected, selected)], subset_by_index=(0, 0))
            state = vectors[:, 0]
            previous = energy
