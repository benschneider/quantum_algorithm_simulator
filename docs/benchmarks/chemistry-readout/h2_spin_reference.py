"""Generate the H2 reference fixture and optionally compare a Quantsim sweep."""

import argparse
import csv
from pathlib import Path

from pyscf import ao2mo, fci, gto, scf


HERE = Path(__file__).resolve().parent
FIXTURE = HERE.parents[2] / "crates/quantsim_ui/tests/data/h2-spin-reference.csv"
DISTANCES = (0.4, 0.5, 0.6, 0.7, 0.74, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 4.0)
TOLERANCE_EH = 1e-7


def reference(distance):
    mol = gto.M(
        atom=[("H", (0, 0, 0)), ("H", (distance, 0, 0))],
        basis="sto-3g", unit="Angstrom", charge=0, spin=0, verbose=0,
    )
    mf = scf.RHF(mol).run(conv_tol=1e-13)
    assert mf.converged
    orbitals = mf.mo_coeff
    h = orbitals.T @ mf.get_hcore() @ orbitals
    eri = ao2mo.kernel(mol, orbitals)
    result = {"r_A": distance}
    # With two electrons M_s = +1 is pure triplet. Its energy equals M_s = 0
    # for this spin-independent Hamiltonian, including at dissociation.
    for name, solver, counts in [
        ("singlet", fci.direct_spin0.FCI(mol), (1, 1)),
        ("triplet", fci.direct_spin1.FCI(mol), (2, 0)),
    ]:
        solver.conv_tol = 1e-13
        energy, vector = solver.kernel(h, eri, 2, counts, ecore=mol.energy_nuc())
        assert solver.converged
        spin, _ = solver.spin_square(vector, 2, counts)
        result[f"pyscf_{name}_Eh"] = energy
        result[f"pyscf_{name}_s2"] = spin
    result["pyscf_gap_Eh"] = result["pyscf_triplet_Eh"] - result["pyscf_singlet_Eh"]
    return result


def write_table(path, columns, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(row[k], ".15g") for k in columns})


def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    r = [row["r_A"] for row in rows]
    fig, (energy, gap) = plt.subplots(2, 1, sharex=True, figsize=(7, 6),
                                      constrained_layout=True, height_ratios=[1.6, 1])
    fig.suptitle("H₂ spin states during bond stretching", fontsize=15)
    for key, ax, color in [("singlet", energy, "#0072B2"), ("triplet", energy, "#D55E00"),
                           ("gap", gap, "#00815D")]:
        ys = [row[f"quantsim_{key}_Eh"] for row in rows]
        refs = [row[f"pyscf_{key}_Eh"] for row in rows]
        ax.plot(r, ys, "-", color=color, linewidth=1.8, label=f"Quantsim {key}")
        ax.plot(r, refs, "o", markerfacecolor="white", markeredgecolor=color,
                markersize=4, label=f"PySCF {key}")
    energy.set_ylabel("Total energy (Eh)")
    gap.set_ylabel("Triplet − singlet (Eh)")
    gap.set_yscale("log")
    gap.set_xlabel("H–H separation (Å)")
    for ax in (energy, gap):
        ax.grid(visible=True, alpha=0.2)
        ax.legend(frameon=False, ncols=2, fontsize=9)
    fig.savefig(HERE / "h2-spin-stretch.png", dpi=170)
    plt.close(fig)


def compare(rows, rust_path):
    with rust_path.open(newline="") as source:
        rust = list(csv.DictReader(source))
    if len(rust) != len(rows):
        raise ValueError("Quantsim must report one result per reference bond length.")
    for row, sample in zip(rows, rust):
        if abs(float(sample["r_A"]) - row["r_A"]) > 1e-12:
            raise ValueError("Quantsim and reference bond lengths differ.")
        for channel in ("singlet", "triplet"):
            for unit in ("Eh", "s2"):
                key = f"{channel}_{unit}"
                row[f"quantsim_{key}"] = float(sample[key])
            assert abs(row[f"quantsim_{channel}_s2"] - row[f"pyscf_{channel}_s2"]) < 1e-10
        row["quantsim_gap_Eh"] = row["quantsim_triplet_Eh"] - row["quantsim_singlet_Eh"]
        for key in ("singlet", "triplet", "gap"):
            error = row[f"quantsim_{key}_Eh"] - row[f"pyscf_{key}_Eh"]
            row[f"{key}_error_Eh"] = error
            if not abs(error) < TOLERANCE_EH:
                raise ValueError(f"{row['r_A']} Å: {key} error {error} Eh")
    columns = ["r_A"]
    for key in ("singlet", "triplet", "gap"):
        columns.extend([f"quantsim_{key}_Eh", f"pyscf_{key}_Eh", f"{key}_error_Eh"])
    for key in ("singlet", "triplet"):
        columns.extend([f"quantsim_{key}_s2", f"pyscf_{key}_s2"])
    write_table(HERE / "h2-spin-comparison.csv", columns, rows)
    plot(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rust", type=Path, help="CSV emitted by the Rust H2 spin sweep")
    args = parser.parse_args()
    data = [reference(r) for r in DISTANCES]
    write_table(FIXTURE, [
        "r_A", "pyscf_singlet_Eh", "pyscf_triplet_Eh", "pyscf_gap_Eh",
        "pyscf_singlet_s2", "pyscf_triplet_s2",
    ], data)
    if args.rust:
        compare(data, args.rust)
