"""Compress complete initial FCIDUMP records acting only on fully occupied orbitals.

For this basis input, a number-conserving ladder monomial involving only filled
orbitals annihilates the determinant or maps it to itself. Its Hermitian part
has the same property. The Jordan–Wigner Pauli words for that Hermitian part
commute, so the compiler's complete product of rotations has exactly the same
action on this determinant. With the QPE control in superposition only a
relative clock phase remains. Intermediate primitive steps are not simulated.
"""
import argparse
import json
from math import fsum, pi
from pathlib import Path

from count_gates import integral_gate_cost
from full_circuit import header, images, integrals, read_recipe


def filled_energy_weight(indices):
    """Expectation on a doubly occupied spatial subspace, including spin sums."""
    if indices[2] == 0:
        return 2 if indices[0] == indices[1] else 0
    # For <a†p a†r a_s a_q> the direct contraction carries four spin
    # combinations, the exchange contraction two; each integral has weight 1/2.
    return sum(
        2 * (p == q and r == s) - (p == s and r == q)
        for p, q, r, s in images(*indices)
    )


def occupied_prefix(path, p):
    records = gates = 0
    contributions = []
    first_untreated = None
    with path.open() as source:
        n, electrons, spin = header(source)
        if (n, electrons, spin) != (p.orbitals, p.electrons, p.ms2):
            raise ValueError("FCIDUMP header disagrees with the plan")
        filled = (electrons - abs(spin)) // 2
        for value, indices in integrals(source):
            if not value or not indices[0]:
                continue
            if max(indices) > filled:
                first_untreated = indices
                break
            records += 1
            gates += integral_gate_cost(n, indices)[0]
            weight = filled_energy_weight(indices)
            if weight:
                contributions.append(value * weight)
    energy = fsum(contributions)
    return {
        "complete_fcidump_records": records,
        "primitive_gates_in_power": gates,
        "first_uncompressed_indices": first_untreated,
        "diagonal_energy_contribution_Ha": energy,
        "equivalent_clock_gate": {
            "id": "ZPow", "qubits": [0], "params": [energy * p.time / (pi * p.slices)],
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recipe", type=Path, help="individual QPE recipe")
    parser.add_argument("--input-dir", required=True, type=Path)
    args = parser.parse_args()
    path, p, _ = read_recipe(args.recipe, args.input_dir)
    print(json.dumps(occupied_prefix(path, p), indent=2))
