"""Replay the molecular-energy calculation and independent four-state diagonalization."""

import argparse
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
from run import build  # noqa: E402

TERMS = ("I", "Z0", "Z1", "Z0Z1", "X0X1", "Y0Y1")
IDENTITY = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
# Matrix tensor factors are (wire 1, wire 0).
OPS = np.array(
    [
        np.kron(a, b)
        for a, b in [
            (IDENTITY, IDENTITY),
            (IDENTITY, Z),
            (Z, IDENTITY),
            (Z, Z),
            (X, X),
            (Y, Y),
        ]
    ]
)


def replay(dest, accuracy=None):
    path = HERE / "h2_terms.csv"
    with path.open() as file:
        source = list(csv.DictReader(file))
    with tempfile.TemporaryDirectory() as folder:
        worker = build(Path(folder), HERE / "h2.rs", ("num_complex", "nalgebra"))
        output = subprocess.check_output([worker, path], text=True).splitlines()
    assert len(source) == len(output)
    if accuracy is not None:
        from energy_accuracy import audit

        audit(source, output, accuracy)
    with dest.open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            [
                "angstrom",
                "theta_rad",
                "hartree_fock_Eh",
                "vqe_total_Eh",
                "exact_total_Eh",
                "abs_energy_error_Eh",
                "max_term_error",
                "max_public_term_error",
                "state_fidelity",
                "public_route",
            ]
        )
        for src, row in zip(source, csv.reader(output)):
            distance, theta, hf, energy = map(float, row[:4])
            assert distance == float(src["distance_angstrom"])
            mps_means = np.array(row[5:11], dtype=float)
            pairs = np.array(row[11:], dtype=float).reshape(4, 2)
            public_state = pairs[:, 0] + 1j * pairs[:, 1]
            weights = np.array([float(src[term]) for term in TERMS])
            matrix = np.einsum("i,ijk->jk", weights, OPS)
            eigvals, eigvecs = np.linalg.eigh(matrix)
            ground = eigvecs[:, 0]
            exact_means = np.array([np.vdot(ground, op @ ground).real for op in OPS])
            public_means = np.array(
                [np.vdot(public_state, op @ public_state).real for op in OPS]
            )
            fidelity = abs(np.vdot(ground, public_state)) ** 2
            energy_error = abs(energy - eigvals[0])
            term_error = max(abs(mps_means - exact_means))
            public_error = max(abs(public_means - exact_means))
            assert abs(np.linalg.norm(public_state) - 1.0) < 1e-12
            assert abs(hf - matrix[1, 1]) < 1e-12
            assert energy_error < 1e-12 and term_error < 1e-12
            assert public_error < 1e-7 and abs(1.0 - fidelity) < 1e-12
            writer.writerow(
                [
                    distance,
                    f"{theta:.12f}",
                    f"{hf:.12f}",
                    f"{energy:.12f}",
                    f"{eigvals[0]:.12f}",
                    f"{energy_error:.4g}",
                    f"{term_error:.4g}",
                    f"{public_error:.4g}",
                    f"{fidelity:.15f}",
                    row[4],
                ]
            )


def plot(data, dest):
    import matplotlib.pyplot as plt

    with data.open() as file:
        rows = list(csv.DictReader(file))
    distance = [float(r["angstrom"]) for r in rows]
    fig, ax = plt.subplots(figsize=(7.3, 4.4), layout="constrained")
    for key, label, color, marker in [
        ("hartree_fock_Eh", "Hartree–Fock determinant", "#91613a", "s"),
        ("vqe_total_Eh", "Quantsim variational energy", "#126996", "o"),
    ]:
        ax.plot(
            distance,
            [float(r[key]) for r in rows],
            marker=marker,
            lw=1.7,
            markersize=5,
            color=color,
            label=label,
        )
    ax.scatter(
        distance,
        [float(r["exact_total_Eh"]) for r in rows],
        marker="+",
        color="black",
        s=23,
        linewidth=1,
        label="Exact diagonalization",
        zorder=4,
    )
    ax.set(
        xlabel="H–H separation (Å)",
        ylabel="Total energy (hartree)",
        title="Stretching molecular hydrogen in a minimal STO-6G basis",
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.2)
    ax.legend(frameon=False)
    fig.savefig(dest, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument(
        "--accuracy", type=Path, help="audit the energy and basis dependence with PySCF"
    )
    args = parser.parse_args()
    replay(args.out, args.accuracy)
    if args.plot:
        plot(args.out, args.plot)
