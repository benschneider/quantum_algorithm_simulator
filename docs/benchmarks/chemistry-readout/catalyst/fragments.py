"""Matched counterpoise fragment calculations for the water cycle."""

import csv
import sys

import numpy as np
from pyscf import gto, mp, scf
from water_cycle import coordinates

SUBSETS = ("P", "E", "W", "PE", "PW", "EW", "PEW")
AUX = "def2-universal-jkfit"


def molecule(basis, w, orientation, subset):
    atoms = coordinates(2.0, w)
    if orientation == "toward":
        atoms[-2:] = [("H", (0.59, -0.76, w)), ("H", (0.59, 0.76, w))]
    assert orientation in ("out", "toward")
    fragments = "PPPP" + "EEEEEE" + "WWW"
    sites = [
        (symbol if f in subset else "ghost-" + symbol, pos)
        for (symbol, pos), f in zip(atoms, fragments, strict=True)
    ]
    mol = gto.M(
        atom=sites,
        charge=-int("P" in subset),
        basis=basis,
        ecp={"Pt": basis} if "P" in subset else {},
        spin=0,
        verbose=0,
        max_memory=1600,
    )
    assert mol.nelectron == sum({"P": 70, "E": 16, "W": 10}[s] for s in subset)
    assert np.array_equal(mol.atom_charges() > 0, [f in subset for f in fragments])
    return mol


def run(basis, orientation):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "basis",
            "orientation",
            "water_A",
            "subset",
            "nao",
            "naux",
            "gap_Eh",
            "rhf_Eh",
            "mp2_Eh",
        ]
    )
    for w in (2.8, 3.6):
        start = None
        for subset in SUBSETS:
            mol = molecule(basis, w, orientation, subset)
            overlap = mol.intor("int1e_ovlp")
            if start is None:
                start = overlap
            assert np.array_equal(start, overlap)
            mf = scf.RHF(mol).density_fit(auxbasis=AUX)
            mf.conv_tol = 1e-11
            mf.max_cycle = 100
            mf.kernel()
            if not mf.converged:
                mf = mf.newton().run()
            assert mf.converged
            k = mol.nelectron // 2
            gap = mf.mo_energy[k] - mf.mo_energy[k - 1]
            assert gap > 0
            calc = mp.MP2(mf).density_fit(auxbasis=AUX)
            corr, _ = calc.kernel(with_t2=False)
            assert np.isfinite(corr) and corr < 0
            out.writerow(
                [
                    basis,
                    orientation,
                    w,
                    subset,
                    mol.nao,
                    mf.with_df.get_naoaux(),
                    gap,
                    mf.e_tot,
                    mf.e_tot + corr,
                ]
            )


if __name__ == "__main__":
    run(*sys.argv[1:])
