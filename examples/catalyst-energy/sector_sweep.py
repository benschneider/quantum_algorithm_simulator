"""Evaluate the published closed-shell Ru FCIDUMPs. Energies are in hartree."""

import argparse
from itertools import combinations
from math import comb
from pathlib import Path
import re

import numpy as np


def read_integrals(path, exact):
    """Read one symmetry representative per integral as in the von Burg archive."""
    with path.open() as source:
        header = ""
        for line in source:
            header += line
            if "&END" in line.upper() or "/" in line:
                break
        n, electrons, ms2 = (
            int(re.search(rf"\b{key}\s*=\s*(-?\d+)", header).group(1))
            for key in ("NORB", "NELEC", "MS2")
        )
        if ms2 != 0 or electrons % 2 or not 0 < electrons <= 2 * n:
            raise ValueError("expected a closed-shell Ru benchmark header")
        occupied = electrons // 2
        dim = comb(n, occupied) ** 2
        if exact and dim > 2000:
            raise ValueError(
                f"{dim} determinants exceed this dense reference's 2000-state limit"
            )
        h = np.zeros((n, n)) if exact else None
        eri = np.zeros((n,) * 4) if exact else None
        diagonal = 0.0
        core = None
        for line in source:
            if not line.strip():
                continue
            value, *indices = line.split()
            v = float(value.replace("D", "E"))
            i, j, k, ell = map(int, indices)
            if not (1 <= j <= i <= n or i == j == 0) or not (
                1 <= ell <= k <= n or k == ell == 0
            ):
                raise ValueError(f"invalid quartet {indices}")
            if i == 0:
                if k or core is not None:
                    raise ValueError("invalid or duplicate constant")
                core = v
            elif k == 0:
                if exact:
                    h[i - 1, j - 1] = h[j - 1, i - 1] = v
                if i == j and i <= occupied:
                    diagonal += 2 * v
            else:
                if max(i, j, k, ell) <= occupied:
                    if i == j and k == ell:
                        diagonal += (1 if i == k else 4) * v
                    elif i == k and j == ell:
                        diagonal -= 2 * v
                if exact:
                    for a, b in ((i - 1, j - 1), (j - 1, i - 1)):
                        for c, d in ((k - 1, ell - 1), (ell - 1, k - 1)):
                            eri[a, b, c, d] = eri[c, d, a, b] = v
        if core is None:
            raise ValueError("missing frozen-core/nuclear constant")
    return n, occupied, dim, core, diagonal, h, eri


def sector_matrix(h, eri, occupied):
    """Apply the normal-ordered fermion Hamiltonian in alpha-major mask order."""
    n = len(h)
    masks = sorted(
        sum(1 << i for i in subset) for subset in combinations(range(n), occupied)
    )
    dets = [a | (b << n) for a in masks for b in masks]
    address = {det: i for i, det in enumerate(dets)}
    matrix = np.zeros((len(dets), len(dets)))

    def transitions(bits, orbitals, *, remove):
        # Each ladder operator crosses all occupied lower spin orbitals.
        for orbital in orbitals:
            flag = 1 << orbital
            if bool(bits & flag) == remove:
                sign = -1 if (bits & (flag - 1)).bit_count() % 2 else 1
                yield orbital, bits ^ flag, sign

    def same_spin(q):
        first = (q // n) * n
        return range(first, first + n)

    for col, det in enumerate(dets):
        for q, qstate, qsign in transitions(det, range(2 * n), remove=True):
            for p, state, psign in transitions(qstate, same_spin(q), remove=False):
                matrix[address[state], col] += qsign * psign * h[p % n, q % n]
            # (pq|rs) multiplies a†_p a†_r a_s a_q in chemists' convention.
            for s, sqstate, ssign in transitions(qstate, range(2 * n), remove=True):
                for r, rsqstate, rsign in transitions(
                    sqstate, same_spin(s), remove=False
                ):
                    for p, state, psign in transitions(
                        rsqstate, same_spin(q), remove=False
                    ):
                        sign = qsign * ssign * rsign * psign
                        matrix[address[state], col] += (
                            0.5 * sign * eri[p % n, q % n, r % n, s % n]
                        )
    return matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fcidump", type=Path)
    parser.add_argument(
        "--exact", action="store_true", help="fully diagonalize a small spin sector"
    )
    parser.add_argument(
        "--matrix",
        type=Path,
        help="write row-major little-endian f64 matrix including its scalar offset",
    )
    parser.add_argument(
        "--verify-pyscf",
        action="store_true",
        help="also solve independently with PySCF",
    )
    args = parser.parse_args()
    exact = args.exact or args.matrix is not None or args.verify_pyscf
    n, nocc, dim, core, diagonal, h, eri = read_integrals(args.fcidump, exact)
    print(
        f"{args.fcidump.name}: {n} orbitals, {nocc}+{nocc} electrons, {dim} determinants"
    )
    print(f"constant={core:.10f}  first_determinant_total={core + diagonal:.10f}")
    if not exact:
        return
    matrix = sector_matrix(h, eri, nocc)
    np.testing.assert_allclose(matrix, matrix.T, rtol=0, atol=1e-12)
    np.testing.assert_allclose(matrix[0, 0], diagonal, rtol=0, atol=1e-10)
    energies, vectors = np.linalg.eigh(matrix)
    ground = float(energies[0])
    residual = np.linalg.norm(matrix @ vectors[:, 0] - ground * vectors[:, 0])
    print(
        f"electronic_range=[{ground:.10f}, {energies[-1]:.10f}]  ground_total={core + ground:.10f}"
    )
    print(
        f"first_determinant_ground_weight={vectors[0, 0] ** 2:.10f}  residual={residual:.3g}"
    )
    if args.verify_pyscf:
        from pyscf import ao2mo, fci
        from pyscf.tools import fcidump

        # Independent file reader and determinant operators. Compare every
        # matrix element in the native determinant order as well as the energy.
        raw = fcidump.read(str(args.fcidump), verbose=False)
        addresses, block = fci.direct_spin1.pspace(
            raw["H1"], raw["H2"], n, 2 * nocc, np=dim
        )
        np.testing.assert_allclose(
            matrix[np.ix_(addresses, addresses)], block, rtol=0, atol=1e-10
        )
        expected, _ = fci.direct_spin1.kernel(
            raw["H1"],
            ao2mo.restore(1, raw["H2"], n),
            n,
            2 * nocc,
            ecore=raw["ECORE"],
            pspace_size=0,
            tol=1e-12,
            max_cycle=150,
        )
        np.testing.assert_allclose(core + ground, expected, rtol=0, atol=1e-8)
        print(
            f"PySCF_ground_total={expected:.10f}  matrix_max_error={np.max(np.abs(matrix[np.ix_(addresses, addresses)] - block)):.3g}"
        )
    if args.matrix:
        matrix.flat[:: dim + 1] += core
        matrix.astype("<f8").tofile(args.matrix)


if __name__ == "__main__":
    main()
