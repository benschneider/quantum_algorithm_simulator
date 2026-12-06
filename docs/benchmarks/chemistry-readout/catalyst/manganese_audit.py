"""Audit the saved Quantsim energies and fixed-orbital electron removal strengths."""

import csv
from pathlib import Path
import sys

import numpy as np
from pyscf import fci, lib, symm
from scipy.linalg import eigh

from manganese_report import EV
from manganese_spectrum import ACTIVE, BASIS, SPACES, STATES, block, spin_basis


def independent(h, eri, size, ne, state):
    # No benchmark determinant enumeration, spin basis, or dense block in this solve.
    spin = (ne[0] - ne[1]) / 2
    ss = spin * (spin + 1)
    solver = fci.addons.fix_spin(fci.direct_spin1_symm.FCISolver(), shift=1, ss=ss)
    solver.orbsym = np.array([symm.irrep_name2id("C2v", x[-2:]) for x in ACTIVE[:size]])
    solver.wfnsym = symm.irrep_name2id("C2v", "B2" if state == "anion" else state)
    solver.davidson_only = True
    solver.pspace_size = 0
    solver.lindep = 1e-20
    solver.max_space = 40
    solver.max_cycle = 250
    solver.conv_tol = 1e-11
    e, v = solver.kernel(h, eri, size, ne)
    assert solver.converged
    assert abs(fci.spin_op.spin_square0(v, size, ne)[0] - ss) < 1e-8
    op = fci.direct_spin1.absorb_h1e(h, eri, size, ne, 0.5)
    residual = np.linalg.norm(
        np.asarray(fci.direct_spin1.contract_2e(op, v, size, ne)) - e * np.asarray(v)
    )
    assert residual < 1e-5
    return e, v, residual


def weights(h, eri, k, ne, name, an, ea):
    addr, m, _, _ = block(k, STATES[name][2], h, eri, ne)
    t = spin_basis(addr, k, ne)
    e, u = eigh(t.T @ m @ t)
    idx = ACTIVE.index({"B1": "2A2", "B2": "11A1"}[name])
    hole = fci.addons.des_a(an, k, (ne[0] + 1, ne[1]), idx).ravel()
    w = (u.T @ (t.T @ hole[addr])) ** 2
    assert 0 < w.sum() <= 1 + 1e-10
    j = np.argmax(w)
    return (w.sum(), w[0] / w.sum(), j, w[j] / w.sum(), (e[j] - ea) * EV)


def run(folder):
    lib.num_threads(1)
    with open(Path(__file__).with_name("manganese_states.csv")) as f:
        saved = {
            (r["basis"], int(r["size"]), r["state"], r["frame"]): float(
                r["quantsim_hartree"]
            )
            for r in csv.DictReader(f)
        }
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "basis",
            "size",
            "state",
            "frame",
            "residual_hartree",
            "state_error_hartree",
            "gap_error_eV",
            "quartet_weight",
            "lowest_fraction",
            "strongest_index",
            "strongest_fraction",
            "strongest_gap_eV",
        ]
    )
    for b in BASIS:
        for k in SPACES:
            for name in STATES:
                for frame in ["relaxed"] if name == "anion" else ["relaxed", "common"]:
                    source = "anion" if frame == "common" else name
                    with np.load(folder / f"{b}-{source}-{k}.npz") as z:
                        h, eri, core = z["h"], z["eri"], float(z["core"])
                        na, nb = map(int, z["nelec"])
                    ne = (na - int(frame == "common"), nb)
                    e, v, residual = independent(h, eri, k, ne, name)
                    err = e + core - saved.pop((b, k, name, frame))
                    assert abs(err) < 1e-8
                    gap = ""
                    strength = [""] * 5
                    if name == "anion":
                        ea, an, da = e, v, err
                    else:
                        gap = (err - da) * EV
                        if frame == "common":
                            strength = weights(h, eri, k, ne, name, an, ea)
                    writer.writerow([b, k, name, frame, residual, err, gap, *strength])
    assert not saved


if __name__ == "__main__":
    run(Path(sys.argv[1]))
