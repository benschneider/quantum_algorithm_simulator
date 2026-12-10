"""Full active-space RHF, MP2, CCSD and perturbative triples from a published pair."""

import argparse
from pathlib import Path
from time import perf_counter

import numpy as np
from pyscf import cc, lib, mp
from pyscf.tools import fcidump


def solve(path):
    start = perf_counter()
    mf = fcidump.to_scf(str(path))
    mf.verbose = 0
    mf.conv_tol = 1e-11
    nocc = mf.mol.nelectron // 2
    dm = np.diag([2.0] * nocc + [0.0] * (mf.mol.nao - nocc))
    mf.kernel(dm0=dm)
    if not mf.converged:
        raise RuntimeError(f"RHF did not converge for {path}")
    second_order = mp.MP2(mf).run()
    coupled = cc.CCSD(mf)
    coupled.conv_tol = 1e-9
    coupled.conv_tol_normt = 1e-7
    coupled.max_cycle = 150
    coupled.kernel()
    if not coupled.converged:
        raise RuntimeError(f"CCSD did not converge for {path}")
    triples = coupled.ccsd_t()
    energies = np.array(
        [mf.e_tot, second_order.e_tot, coupled.e_tot, coupled.e_tot + triples]
    )
    print(
        path.name,
        *(f"{e:.10f}" for e in energies),
        f"{perf_counter() - start:.2f}s",
        flush=True,
    )
    return energies


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("intermediate", type=Path)
    parser.add_argument("transition", type=Path)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    lib.num_threads(args.threads)
    print("geometry RHF_Ha MP2_Ha CCSD_Ha CCSD(T)_Ha elapsed", flush=True)
    intermediate = solve(args.intermediate)
    transition = solve(args.transition)
    print("barrier_Ha", *(f"{e:.10f}" for e in transition - intermediate))
