"""H2 orbital-pair subspace and signed-state readout at both cc-pVQZ geometries."""

import argparse
import csv
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from pyscf import ao2mo, fci, gto, lib, scf
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator, eigsh


def orbitals(geminal):
    # A real two-electron singlet is a symmetric matrix in (alpha, beta) orbitals.
    values, vectors = np.linalg.eigh((geminal + geminal.T) / 2)
    return vectors[:, np.argsort(-abs(values), kind="stable")]


def branch_angles(target):
    wires = (len(target) - 1).bit_length()
    for t in reversed(range(wires)):
        branches = target.reshape(-1, 2, 1 << t)
        pairs = np.linalg.norm(branches, axis=2) if t else branches[:, :, 0]
        yield 2 * np.arctan2(pairs[:, 1], pairs[:, 0])


def encode(c):
    # Balanced real amplitude preparation on a binary index of doubly occupied
    # orbitals. Implement each multiplexed Ry using Gray-code CX controls.
    wires = (len(c) - 1).bit_length()
    target = np.pad(c, (0, (1 << wires) - len(c)))
    gates = []
    for t, angles in zip(reversed(range(wires)), branch_angles(target), strict=True):
        count = len(angles)
        for j in range(count):
            gray = j ^ (j >> 1)
            angle = (
                sum(
                    (-1 if (gray & b).bit_count() % 2 else 1) * theta
                    for b, theta in enumerate(angles)
                )
                / count
            )
            gates.append(f"Ry {t} {angle:.17g}")
            if count > 1:
                nxt = (j + 1) % count
                bit = (gray ^ nxt ^ (nxt >> 1)).bit_length() - 1
                gates.append(f"CX {t + 1 + bit} {t}")
    return wires, target, gates


def public_readout(worker, tmp, c, matrix):
    n, target, gates = encode(c)
    g, q, out = [tmp / key for key in ["gates", "queries", "amplitudes"]]
    g.write_text("\n".join(gates))
    q.write_text("\n".join(str(j) for j in range(len(target))))
    report = subprocess.check_output([worker, str(n), g, q, out], text=True)
    state = np.fromfile(out, dtype="<c16")
    assert state.shape == target.shape
    norm = np.linalg.norm(state)
    assert abs(norm - 1) < 1e-5
    state /= norm
    if np.vdot(target, state).real < 0:
        state = -state
    amplitude_error = np.max(abs(target - state))
    assert amplitude_error < 1e-5
    # Only the first k addresses encode physical orbitals. Check leakage before
    # projection; report Rayleigh energy for this same restricted Hamiltonian.
    leakage = np.linalg.norm(state[len(c) :]) ** 2
    assert leakage < 1e-11
    retained = state[: len(c)]
    energy = (
        np.vdot(retained, matrix @ retained).real / np.vdot(retained, retained).real
    )
    return report.split(",")[0], n, len(gates), amplitude_error, leakage, energy


def geometry(distance, worker, tmp, writer):
    mol = gto.M(
        atom=[("H", (0, 0, 0)), ("H", (0, 0, distance))],
        basis="cc-pvqz",
        unit="Angstrom",
        verbose=0,
    )
    mf = scf.RHF(mol).run(conv_tol=1e-13)
    assert mf.converged
    mo = mf.mo_coeff
    h = mo.T @ mf.get_hcore() @ mo
    eri = ao2mo.kernel(mol, mo)
    n, nuclear = len(h), mol.energy_nuc()
    assert n == 60
    # Independent full alpha-beta determinant action in the RHF basis.
    four = ao2mo.restore(1, eri, n)
    interaction = np.ascontiguousarray(four.transpose(0, 2, 1, 3)).reshape(n * n, n * n)

    def action(c):
        return h @ c + c @ h + (interaction @ c.ravel()).reshape(n, n) + nuclear * c

    hf = np.zeros((n, n))
    hf[0, 0] = 1
    operator = LinearOperator(
        (n * n, n * n), matvec=lambda c: action(c.reshape(n, n)).ravel(), dtype=float
    )
    eig, vec = eigsh(operator, k=1, which="SA", v0=hf.ravel(), tol=1e-13, ncv=32)
    exact, ci = eig[0], vec[:, 0].reshape(n, n)
    assert np.linalg.norm(ci - ci.T) < 1e-10
    effective = fci.direct_spin1.absorb_h1e(h, eri, n, mol.nelec, 0.5)
    reference_residual = np.linalg.norm(
        np.asarray(fci.direct_spin1.contract_2e(effective, ci, n, mol.nelec))
        - (exact - nuclear) * ci
    )
    assert reference_residual < 1e-9

    idx = np.arange(n)
    hd = np.diag(h)
    diagonal = (
        nuclear
        + hd[:, None]
        + hd[None, :]
        + four[idx[:, None], idx[:, None], idx[None, :], idx[None, :]]
    )
    eps = mf.mo_energy
    first = hf.copy()
    first[1:, 1:] = four[0, 1:, 0, 1:] / (2 * eps[0] - eps[1:, None] - eps[None, 1:])
    start = orbitals(first)
    ideal = orbitals(ci)
    for cap in [2, 4, 8, 12, 16, 24, 32, 48, 60]:
        for method, basis, steps in [
            ("canonical", np.eye(n), 0),
            ("natural-oracle", ideal, 0),
            ("residual", start, 4),
        ]:
            v = basis[:, :cap]
            for step in range(steps + 1):
                # |ii> to |jj> uses (ij|ij). Single-electron and nuclear terms are diagonal.
                hpair = lib.unpack_tril(np.diag(ao2mo.incore.full(eri, v)))
                hpair += np.diag(2 * np.diag(v.T @ h @ v) + nuclear)
                e, coeff = eigh(hpair, subset_by_index=[0, 0])
                e, c = e[0], coeff[:, 0]
                state = (v * c) @ v.T
                applied = action(state)
                assert abs(np.sum(state * applied) - e) < 1e-10 and e >= exact - 1e-10
                residual = applied - e * state
                route, wires, gates, err, leakage, public = public_readout(
                    worker, tmp, c, hpair
                )
                assert abs(public - e) < 1e-10
                writer.writerow(
                    [
                        distance,
                        method,
                        step,
                        cap,
                        wires,
                        gates,
                        route,
                        f"{exact:.15f}",
                        f"{reference_residual:.3e}",
                        f"{e:.15f}",
                        f"{public:.15f}",
                        f"{(public - exact) * 1e3:.9f}",
                        f"{np.linalg.norm(residual):.8e}",
                        f"{err:.4e}",
                        f"{leakage:.4e}",
                    ]
                )
                if step < steps:
                    # A diagonal preconditioner in the full RHF determinant space;
                    # use the corrected trial to propose the next k orbitals.
                    assert np.min(abs(e - diagonal)) > 1e-8
                    v = orbitals(state + residual / (e - diagonal))[:, :cap]
    print(distance, exact, reference_residual, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("worker", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    os.environ["RAYON_NUM_THREADS"] = "1"
    with (
        tempfile.TemporaryDirectory() as folder,
        args.output.open("w", newline="") as out,
    ):
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            "angstrom method correction pairs qubits gates route reference_Eh reference_residual_Eh projected_Eh public_Eh public_error_mEh full_residual_Eh max_amplitude_error padding_probability".split()
        )
        for distance in [0.75, 1.5]:
            geometry(distance, args.worker.resolve(), Path(folder), writer)
