"""Generate STO-3G H-chain Hamiltonians, optimize a pair-state trial, verify against FCI."""

import argparse
import csv
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
from run import build

import numpy as np
from pyscf import ao2mo, fci, gto, lib, scf
from scipy.optimize import minimize

lib.num_threads(1)


def projected_matrix(masks, h, eri):
    # Real canonical RHF orbitals; chemists' ERI indices. This is <P|H_el|P'>,
    # where each P is a product of doubly occupied orbitals.
    n = len(h)
    mat = np.zeros((len(masks), len(masks)))
    for a, mask in enumerate(masks):
        occupied = [i for i in range(n) if mask >> i & 1]
        mat[a, a] = 2 * sum(h[i, i] for i in occupied) + sum(
            2 * eri[i, i, j, j] - eri[i, j, j, i] for i in occupied for j in occupied
        )
        for b, other in enumerate(masks[:a]):
            moved = [i for i in range(n) if (mask ^ other) >> i & 1]
            if len(moved) == 2:
                i, j = moved
                mat[a, b] = mat[b, a] = eri[i, j, i, j]
    return mat


def pair_gate_reference(masks, n, theta):
    """Apply two-level rotations directly to determinant coefficients."""
    k = n // 2
    state = np.zeros(len(masks))
    state[0] = 1.0
    pos = {mask: i for i, mask in enumerate(masks)}
    for (i, a), angle in zip(((i, a) for i in range(k) for a in range(k, n)), theta):
        c, s = np.cos(angle / 2.0), np.sin(angle / 2.0)
        for m, mask in enumerate(masks):
            if mask >> i & 1 and not (mask >> a & 1):
                j = pos[mask ^ (1 << i) ^ (1 << a)]
                state[m], state[j] = (
                    c * state[m] + s * state[j],
                    -s * state[m] + c * state[j],
                )
    return state


def ritz(start, apply, dimension=8):
    """Classical Krylov control with reorthogonalization and a projected eigensolve."""
    basis = []
    images = []
    q = start.ravel().copy()
    for _ in range(dimension):
        basis.append(q.copy())
        hq = np.asarray(apply(q.reshape(start.shape))).ravel()
        images.append(hq.copy())
        q = hq.copy()
        for _ in range(2):
            for direction in basis:
                q -= np.dot(direction, q) * direction
        norm = np.linalg.norm(q)
        if norm < 1e-12:
            break
        q /= norm
    projected = np.array(basis) @ np.array(images).T
    return np.linalg.eigvalsh((projected + projected.T) / 2.0)[0], len(basis)


def geometry(worker, n, spacing, selected_writer=None, fixture_dir=None):
    mol = gto.M(
        atom=[("H", (0.0, 0.0, q * spacing)) for q in range(n)],
        basis="sto-3g",
        unit="Angstrom",
        charge=0,
        spin=0,
        verbose=0,
    )
    rhf = scf.RHF(mol)
    rhf.conv_tol = 1e-12
    rhf.kernel()
    assert rhf.converged
    k = n // 2
    assert mol.nelec == (k, k)
    mo = rhf.mo_coeff
    h = mo.T @ rhf.get_hcore() @ mo
    eri = ao2mo.restore(1, ao2mo.kernel(mol, mo), n)
    nuclear = mol.energy_nuc()
    masks = tuple(map(int, fci.cistring.make_strings(range(n), k)))
    assert list(masks) == sorted(masks)
    h_pair = projected_matrix(masks, h, eri)
    hf = h_pair[0, 0] + nuclear
    assert abs(hf - rhf.e_tot) < 1e-9
    pair_min = np.linalg.eigvalsh(h_pair)[0] + nuclear
    # PySCF solves in all fixed-N_alpha, fixed-N_beta determinants, including broken pairs.
    solver = fci.direct_spin1.FCI()
    solver.conv_tol = 1e-13
    fci_total, fci_state = solver.kernel(h, eri, n, (k, k), ecore=nuclear)
    assert solver.converged
    s2, _ = solver.spin_square(fci_state, n, (k, k))
    assert abs(s2) < 1e-8

    kernel_ms = []
    methods = set()
    norm_errors = []
    with subprocess.Popen(
        [worker, str(n)],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
        bufsize=1,
    ) as proc:

        def probe(x):
            proc.stdin.write(" ".join(map(str, x)) + "\n")
            proc.stdin.flush()
            route, duration, *numbers = proc.stdout.readline().split()
            methods.add(route)
            kernel_ms.append(float(duration))
            state = np.array(numbers, dtype=float)
            assert len(state) == len(masks)
            # Read all number-conserving outcomes. Accept only floating-point roundoff in norm.
            norm = np.linalg.norm(state)
            norm_errors.append(abs(norm - 1))
            assert norm_errors[-1] < 1e-6
            return state / norm

        def cost(x):
            state = probe(x)
            return float(state @ (h_pair @ state)) + nuclear

        start = time.perf_counter()
        # A symmetric numerical derivative avoids bias from f32 gate parameters.
        result = minimize(
            cost,
            np.zeros(k * (n - k)),
            method="BFGS",
            jac="3-point",
            options={"gtol": 5e-7, "finite_diff_rel_step": 0.002, "maxiter": 250},
        )
        # Guard convergence independently of scipy's line-search status.
        x = result.x
        eps = 0.0005
        check_gradient = []
        for i in range(len(x)):
            delta = np.zeros_like(x)
            delta[i] = eps
            check_gradient.append((cost(x + delta) - cost(x - delta)) / (2 * eps))
        assert np.max(np.abs(check_gradient)) < 2e-5, (result.message, check_gradient)
        state = probe(x)
        elapsed_ms = 1000 * (time.perf_counter() - start)
        proc.stdin.close()
        assert proc.wait() == 0

    amplitude_error = max(abs(state - pair_gate_reference(masks, n, x)))
    assert amplitude_error < 1e-7
    var_el = state @ (h_pair @ state)
    var_total = var_el + nuclear
    trial = np.diag(state)
    if selected_writer is not None or fixture_dir is not None:
        # Spatial inversion exchanges the identical 1s functions at the ends.
        # Check that each canonical orbital has definite inversion parity.
        inversion = mo.T @ rhf.get_ovlp() @ mo[::-1, :]
        orbital_parity = np.sign(inversion.diagonal())
        assert np.max(np.abs(inversion - np.diag(orbital_parity))) < 1e-8
        if selected_writer is not None:
            from selected import sweep

            string_parity = np.array([
                np.prod([p for i, p in enumerate(orbital_parity) if mask >> i & 1])
                for mask in masks
            ])
            sweep(selected_writer, n, spacing, h, eri, trial, nuclear, fci_total, string_parity)
    effective = fci.direct_spin1.absorb_h1e(h, eri, n, (k, k), 0.5)
    applied = np.asarray(fci.direct_spin1.contract_2e(effective, trial, n, (k, k)))
    pyscf_trial = np.vdot(trial, applied).real + nuclear
    assert abs(var_total - pyscf_trial) < 1e-9
    residual = applied - var_el * trial
    broken_residual = (
        np.linalg.norm(residual - np.diag(np.diag(residual))) ** 2
        / np.linalg.norm(residual) ** 2
    )
    start_time = time.perf_counter()
    ritz_el, dimension = ritz(
        trial, lambda q: fci.direct_spin1.contract_2e(effective, q, n, (k, k))
    )
    krylov_ms = 1000 * (time.perf_counter() - start_time)
    extended = ritz_el + nuclear
    hf_state = np.zeros_like(trial)
    hf_state[0, 0] = 1
    hf_ritz_el, _ = ritz(
        hf_state, lambda q: fci.direct_spin1.contract_2e(effective, q, n, (k, k))
    )
    hf_ritz_gap = hf_ritz_el + nuclear - fci_total
    assert hf_ritz_gap >= -1e-10
    assert fci_total - 1e-10 <= extended <= var_total + 1e-10
    assert (
        fci_total <= pair_min + 1e-9 and pair_min <= var_total + 1e-9 and var_total < hf
    )
    if fixture_dir is not None:
        stem = f"h{n}-{spacing}"
        with (fixture_dir / (stem + ".bin")).open("wb") as f:
            np.asarray(n, dtype="<u4").tofile(f)
            np.asarray(h, dtype="<f8", order="C").tofile(f)
            np.asarray(eri, dtype="<f8", order="C").tofile(f)
        np.savez(
            fixture_dir / (stem + ".npz"), masks=np.array(masks, dtype=np.uint64),
            amplitudes=state, parity=orbital_parity.astype(np.int8), nuclear=nuclear,
            fci_total=fci_total, seed_kind="optimized_paired_circuit", seed_total=var_total,
            angles=x, circuit_evaluations=len(kernel_ms),
        )
    return [
        n,
        spacing,
        2 * n,
        len(masks),
        len(masks) ** 2,
        nuclear,
        hf,
        var_el,
        var_total,
        pair_min,
        fci_total,
        var_total - fci_total,
        abs(var_total - pyscf_trial),
        np.max(norm_errors),
        amplitude_error,
        broken_residual,
        dimension,
        extended,
        extended - fci_total,
        hf_ritz_gap,
        krylov_ms,
        len(x),
        result.nit,
        len(kernel_ms),
        np.median(kernel_ms),
        elapsed_ms,
        "+".join(sorted(methods)),
    ]


def main(out, selected_out=None, fixture_dir=None, widths=None):
    names = "atoms spacing_A spin_orbitals paired_determinants fci_determinants nuclear_Eh rhf_total_Eh variational_electronic_Eh variational_total_Eh paired_exact_total_Eh fci_total_Eh variational_gap_Eh trial_expectation_error_Eh max_raw_norm_error max_trial_amplitude_error broken_pair_residual_weight krylov_dim krylov_total_Eh krylov_gap_Eh hf_seed_krylov_gap_Eh krylov_ms parameters iterations circuit_evaluations median_lookup_ms fit_and_check_ms routes"
    from contextlib import ExitStack

    with ExitStack() as stack:
        d = stack.enter_context(tempfile.TemporaryDirectory())
        fp = stack.enter_context(out.open("w", newline=""))
        selected_writer = None
        if selected_out:
            selected_writer = csv.writer(stack.enter_context(selected_out.open("w", newline="")), lineterminator="\n")
            selected_writer.writerow("atoms spacing_A selection determinants inversion_sector full_determinants total_Eh gap_Eh".split())
        exe = build(Path(d), HERE / "paired.rs")
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(names.split())
        if fixture_dir is not None:
            fixture_dir.mkdir(parents=True, exist_ok=True)
        for n in widths or ([4, 6, 8] if fixture_dir is not None else [4, 6]):
            for spacing in [0.8, 1.6]:
                row = geometry(exe, n, spacing, selected_writer if n <= 6 else None, fixture_dir)
                writer.writerow(row)
                fp.flush()
                print(n, spacing, row[8:11], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("selected_out", nargs="?", type=Path)
    parser.add_argument("--fixtures", type=Path, help="also generate H8 and save integrals and seeds")
    parser.add_argument("--widths", nargs="+", type=int, choices=[4, 6, 8, 10])
    args = parser.parse_args()
    main(args.out, args.selected_out, args.fixtures, args.widths)
