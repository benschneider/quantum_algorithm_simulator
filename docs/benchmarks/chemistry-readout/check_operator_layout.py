"""Verify the external H₂ benchmark operator against PySCF's full expansion."""

import trial_sweep as sweep  # sets the numerical thread count before imports

import numpy as np
from pyscf import ao2mo, gto, scf


def identical(a, b):
    if a.shape != b.shape or a.dtype != b.dtype:
        raise AssertionError("different shape or dtype")
    # Bound temporary comparison storage. Include signed zero bits.
    for x, y in zip(a.view(np.uint64), b.view(np.uint64)):
        if not np.array_equal(x, y):
            raise AssertionError("different integral bits")


def check(packed, n):
    full = ao2mo.restore(1, packed, n)
    actual = sweep.operator_layout(packed, n)
    assert actual.flags.c_contiguous
    identical(full.transpose(0, 2, 1, 3), actual.reshape(n, n, n, n))


def main():
    rng = np.random.default_rng(311)
    for n in (1, 2, 3, 7, 16, 31):
        m = n * (n + 1) // 2
        packed = rng.standard_normal((m, m))
        packed.flat[::7] = -0.0
        packed.flat[1::7] = np.nextafter(0., 1.)
        check(packed, n)
    for basis, n in sweep.SIZES.items():
        for d in sweep.DISTANCES:
            mol = gto.M(atom=f"H 0 0 0; H 0 0 {d}", unit="Angstrom", basis=basis, verbose=0)
            mf = scf.RHF(mol).run(conv_tol=1e-13)
            assert mf.converged
            packed = ao2mo.kernel(mol, mf.mo_coeff)
            identical(packed, ao2mo.kernel(mol, mf.mo_coeff, **sweep.BOUNDED_OPTIONS))
            check(packed, n)
        print(basis, len(sweep.DISTANCES), "packed and expanded operators match bitwise")


if __name__ == "__main__":
    main()
