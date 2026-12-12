"""Count the primitive execution schedule of a complete catalyst QPE recipe."""

import argparse
from functools import cache
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from full_circuit import (
    circuit,
    controlled_word,
    header,
    integrals,
    paulis,
    read_recipe,
)


@cache
def record_cost(rank_pattern):
    """Tabulate one integral's gate cost as a function of its orbital gaps.

    Equality and relative order determine the fermion signs and Pauli words.
    Stretching a gap only lengthens Jordan–Wigner Z strings across that gap.
    Each extra supported wire adds two parity-chain CNOTs to that rotation.
    """
    ranks = len(set(rank_pattern))
    # Put rank r at zero-based orbital 2*r. Each gap has one probe wire,
    # including the gap from the last alpha orbital to the first beta.
    indices = [2 * r + 1 for r in rank_pattern]
    if len(indices) == 2:
        indices.extend([0, 0])
    gap_cost = [0] * (2 * ranks - 1)
    gates = clock_gates = 0
    with TemporaryDirectory() as tmp:
        exemplar = Path(tmp) / "single-integral.FCIDUMP"
        exemplar.write_text(
            f"&FCI NORB={2 * ranks},NELEC=2,MS2=0,\n&END\n"
            + "1.0 "
            + " ".join(map(str, indices))
            + "\n"
        )
        for x, z, coeff in paulis(exemplar):
            for op in controlled_word(0, 1, x, z, coeff):
                gates += 1
                clock_gates += 0 in op["qubits"]
            for gap in range(len(gap_cost)):
                if (x | z) & (1 << (2 * gap + 1)):
                    gap_cost[gap] += 2
    return gates - sum(gap_cost), gap_cost, clock_gates


def integral_gate_cost(orbitals, indices):
    row = indices if indices[2] else indices[:2]
    sites = sorted(set(row))
    pattern = tuple(sites.index(site) for site in row)
    base, gap_cost, control = record_cost(pattern)
    spin_sites = sites + [site + orbitals for site in sites]
    gates = base + sum(
        cost * (right - left - 1)
        for left, right, cost in zip(spin_sites, spin_sites[1:], gap_cost)
    )
    return gates, control


def count_sweep(path):
    gates = clock_gates = 0
    before_empty_orbital = None
    with path.open() as source:
        orbitals, electrons, spin = header(source)
        for value, indices in integrals(source):
            if not value or not indices[0]:
                continue
            row = indices if indices[2] else indices[:2]
            sites = sorted(set(row))
            if (
                before_empty_orbital is None
                and sites[-1] > (electrons + abs(spin)) // 2
            ):
                before_empty_orbital = gates
            cost, control = integral_gate_cost(orbitals, indices)
            gates += cost
            clock_gates += control
    return gates, clock_gates, before_empty_orbital


def check_small():
    """Compare the shortcut with actually emitting every gate for one sweep."""
    for geometry in ("II", "II-III"):
        path = (
            Path(__file__).with_name("inputs") / f"{geometry}-highCD-cas6-fb-8e6o.txt"
        )
        direct = clock = 0
        for x, z, coeff in paulis(path):
            for op in controlled_word(0, 1, x, z, coeff):
                direct += 1
                clock += 0 in op["qubits"]
        if count_sweep(path)[:2] != (direct, clock):
            raise ValueError(f"direct enumeration disagrees on {path.name}")
        print(f"{path.name}: checked {direct} primitive gates per sweep")


def count_recipe(recipe, input_dir):
    path, plan, stages = read_recipe(recipe, input_dir)
    gates, clock, first_empty = count_sweep(path)
    controls = [s for s in stages if s["operation"] == "controlled_evolution"]
    others = [s for s in stages if s["operation"] != "controlled_evolution"]
    overhead = sum(1 for _ in circuit(path, plan, others))
    sweeps = sum(s["sweeps"] for s in controls)
    return {
        "recipe": recipe.name,
        "primitive_gates_per_sweep": gates,
        "sweeps": sweeps,
        "total_primitive_gates": gates * sweeps + overhead,
        "shared_clock_wire_depth_lower_bound": clock
        * max(s["sweeps"] for s in controls),
        "gates_before_first_integral_touching_an_empty_spatial_orbital": (
            plan.electrons + plan.bits + first_empty
            if first_empty is not None
            else None
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "recipe", nargs="*", type=Path, help="complete .qpe.json program"
    )
    parser.add_argument(
        "--input-dir", type=Path, default=Path("target/catalyst-energy")
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="validate against both bundled small FCIDUMPs",
    )
    args = parser.parse_args()
    if not args.check and not args.recipe:
        parser.error("provide a recipe or --check")
    if args.check:
        check_small()
    for recipe in args.recipe:
        print(json.dumps(count_recipe(recipe, args.input_dir), indent=2), flush=True)
