"""Build both anion operators, independently check their action against PySCF."""

from pathlib import Path
import sys
import numpy as np
from pyscf import fci, lib
from manganese_extent import setup
from manganese_spectrum import block, spin_basis
from water_cycle import build


def make(folder, small, large):
    lib.num_threads(1)
    build(
        folder,
        Path(__file__).with_name("manganese_plan.rs"),
        rustc_args=("--crate-type=cdylib",),
    )
    for k in (6, 23):
        if k == 6:
            with np.load(small / "def2-tzvpd-anion-6.npz") as z:
                h, eri, core = z["h"], z["eri"], float(z["core"])
                ne = tuple(map(int, z["nelec"]))
            addr, m, total, _ = block(k, 3, h, eri, ne)
            t = spin_basis(addr, k, ne)
            m = t.T @ m @ t
        else:
            cas, labels, _ = setup(large, "def2-tzvpd", 23, "anion")
            h, core = cas.get_h1eff()
            eri = cas.get_h2eff()
            ne = cas.nelecas
            assert ne == (23, 19)
            # Alpha shell full. Symmetry equals the product of beta-hole irreps.
            occ = fci.cistring.make_strings(range(23), 19)
            ir = np.zeros(len(occ), int)
            for i, s in enumerate(labels):
                ir ^= ((~occ >> i) & 1) * {"A1": 0, "A2": 1, "B1": 2, "B2": 3}[s]
            total = len(occ)
            diag = fci.direct_spin1.make_hdiag(h, eri, k, ne).ravel()
            addr, m = fci.direct_spin1.pspace(
                h,
                eri,
                k,
                ne,
                hdiag=np.where(ir == 3, diag, np.inf),
                np=int((ir == 3).sum()),
            )
            assert np.array_equal(np.sort(addr), np.flatnonzero(ir == 3))
            t = None
        order = np.argsort(m.diagonal(), kind="stable")
        m = m[np.ix_(order, order)]
        if t is None:
            addr = addr[order]
        else:
            t = t[:, order]
        assert len(m) == {6: 9, 23: 2240}[k]
        op = fci.direct_spin1.absorb_h1e(h, eri, k, ne, 0.5)
        off = m[0, 0]
        m.flat[:: len(m) + 1] -= off
        rng = np.random.default_rng(881)
        worst = 0.0
        for _ in range(3):
            x = rng.normal(size=len(m))
            x /= np.linalg.norm(x)
            v = np.zeros(total)
            v[addr] = x if t is None else t @ x
            hv = (
                np.asarray(fci.direct_spin1.contract_2e(op, v, k, ne)).ravel() - off * v
            )
            res = m @ x
            hv[addr] -= res if t is None else t @ res
            worst = max(worst, np.linalg.norm(hv))
        assert worst < 1e-9
        print(k, len(m), np.count_nonzero(m), worst, flush=True)
        np.save(folder / f"{k}.npy", m)
        np.save(folder / f"{k}-core.npy", core + off)
        np.savez(
            folder / f"{k}-audit.npz",
            addr=addr,
            t=np.empty((0, 0)) if t is None else t,
            ne=ne,
            total=total,
            op=op,
            off=off,
        )


if __name__ == "__main__":
    make(*map(Path, sys.argv[1:]))
