"""Variational frontier-space FCI for the published closed-shell catalyst inputs.

Usage: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    python selected_space.py II.txt TS.txt --widths 2 4 6 8 10 12
Dependencies: numpy, pyscf==2.10.0. The first NELEC/2 orbitals are occupied in
the reference. All orbital labels below follow the FCIDUMP's original order.
"""

import argparse
import csv
import math
import sys
from time import perf_counter

import numpy as np
from pyscf import ao2mo, fci
from pyscf.tools import fcidump


def closed_shell_energy(h, eri, core, occ):
    v = eri[:occ, :occ, :occ, :occ]
    return (
        core
        + 2 * np.trace(h[:occ, :occ])
        + 2 * np.einsum("iijj", v)
        - np.einsum("ijji", v)
    )


def project(h, eri, core, frozen, stop):
    """Freeze [0,frozen) doubly occupied and [stop,NORB) empty."""
    a = slice(frozen, stop)
    effective_h = h[a, a].copy()
    effective_h += 2 * np.einsum("pqii->pq", eri[a, a, :frozen, :frozen])
    effective_h -= np.einsum("piiq->pq", eri[a, :frozen, :frozen, a])
    return (
        effective_h,
        eri[a, a, a, a].copy(),
        closed_shell_energy(h, eri, core, frozen),
    )


def calculate(path, widths):
    data = fcidump.read(str(path), verbose=False)
    orbitals, electrons = data["NORB"], data["NELEC"]
    if data["MS2"] != 0 or electrons % 2:
        raise ValueError("expected the even-electron MS2=0 catalyst input")
    if any(w < 1 or w > orbitals for w in widths):
        raise ValueError(f"widths must be in 1..{orbitals}")
    h = data["H1"]
    eri = ao2mo.restore(1, data["H2"], orbitals)
    core = data["ECORE"]
    occ = electrons // 2
    reference = closed_shell_energy(h, eri, core, occ)
    lowest = reference
    energies = {}
    for width in sorted(set(widths)):
        # Center the nested window at the reference occupied/virtual boundary.
        frozen = max(0, min(occ - width // 2, orbitals - width))
        h1, h2, shift = project(h, eri, core, frozen, frozen + width)
        pairs = occ - frozen
        if abs(closed_shell_energy(h1, h2, shift, pairs) - reference) > 1e-8:
            raise ArithmeticError(
                "projected reference energy differs from full-H reference"
            )
        solver = fci.direct_spin0.FCI()
        solver.conv_tol = 1e-12
        solver.max_cycle = 200
        start = perf_counter()
        eigenvalue, ci = solver.kernel(h1, h2, width, (pairs, pairs))
        # Calculate the eigenpair residual in the retained CI space.
        h_eff = solver.absorb_h1e(h1, h2, width, (pairs, pairs), 0.5)
        applied = solver.contract_2e(h_eff, ci, width, (pairs, pairs))
        residual = np.linalg.norm(np.asarray(applied) - eigenvalue * np.asarray(ci))
        energy = shift + eigenvalue
        if not solver.converged or residual > 1e-6 or energy > lowest + 1e-8:
            raise ArithmeticError(
                f"width {width}: converged={solver.converged}, residual={residual}, energy={energy}, previous={lowest}"
            )
        lowest = energy
        energies[width] = energy
        print(
            f"{path}: [{frozen + 1},{frozen + width}], {pairs * 2}e/{width}o, "
            f"{math.comb(width, pairs) ** 2} determinants, "
            f"E={energy:.10f} Ha, lowering={reference - energy:.8f} Ha, "
            f"projected residual={residual:.3g} Ha, solve={perf_counter() - start:.3f}s",
            file=sys.stderr,
            flush=True,
        )
    return reference, energies


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("intermediate", help="intermediate II FCIDUMP")
    parser.add_argument("transition_state", help="II–III transition-state FCIDUMP")
    parser.add_argument("--widths", nargs="+", type=int, default=[2, 4, 6, 8])
    args = parser.parse_args()
    ref_ii, ii = calculate(args.intermediate, args.widths)
    ref_ts, ts = calculate(args.transition_state, args.widths)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        ["frontier_orbitals", "II_Ha", "II_III_Ha", "electronic_barrier_Ha"]
    )
    for w in [0, *ii]:
        e0, e1 = (ref_ii, ref_ts) if w == 0 else (ii[w], ts[w])
        writer.writerow([w, f"{e0:.10f}", f"{e1:.10f}", f"{e1 - e0:.10f}"])
