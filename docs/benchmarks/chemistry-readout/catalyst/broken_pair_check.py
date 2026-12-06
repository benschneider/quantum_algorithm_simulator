"""Untimed independent dense ceiling check and omitted-space diagnostic."""

import csv
import numpy as np
from scipy.linalg import eigh
from pyscf import fci
from broken_pair import HERE, MODELS, Space, active_integrals, spin_square, save


def check():
    with open(HERE / "broken_pair.csv") as f:
        values = {
            (r["model"], r["method"]): float(r["total_Eh"]) for r in csv.DictReader(f)
        }
    rows = []
    for name, args in MODELS.items():
        n, k, h, v, core = active_integrals(*args)
        for triplet in (False, True):
            s = Space(h, v, k, triplet=triplet)
            method = "triplet_all" if triplet else "all"
            ids = np.arange(len(s.a))
            assert len(ids) == 2520
            # Build in tiles through Slater-Condon determinant matrix elements.
            # Timed calculation used matrix-free H action and iterative eigsh.
            m = np.zeros((s.base + len(ids),) * 2)
            chunks = np.array_split(ids, 8)
            for i, a in enumerate(chunks):
                for b in chunks[: i + 1]:
                    sub = a if a is b else np.r_[a, b]
                    coord = np.r_[np.arange(s.base), sub + s.base]
                    m[np.ix_(coord, coord)] = s.matrix(sub)
            eig, u = eigh(m, subset_by_index=[0, 0])
            e = eig[0]
            x = s.expand(u[:, 0], ids)
            ss = fci.spin_op.spin_square(x, n, (k, k))[0]
            assert abs(ss - 2 * triplet) < 1e-9
            r = s.apply(x) - e * x
            bp = np.bitwise_count(s.strings[:, None] ^ s.strings[None, :]) // 2
            assert np.linalg.norm(r[bp <= 1]) < 1e-9
            norms = [np.linalg.norm(r[bp == j]) for j in (2, 3, 4)]
            assert norms[-1] < 1e-12
            error = ""
            if (name, method) in values:
                error = abs(e + core - values[name, method])
                assert error < 1e-9
            rows.append(
                dict(
                    model=name,
                    spin=int(triplet),
                    dimension=len(m),
                    total_Eh=e + core,
                    solver_error_Eh=error,
                    two_pair_residual_Eh=norms[0],
                    three_pair_residual_Eh=norms[1],
                    four_pair_residual_Eh=norms[2],
                    two_pair_share_pct=100 * norms[0] ** 2 / np.linalg.norm(r) ** 2,
                )
            )
        # Independently check the sparse spin penalty on a generic state.
        z = np.random.default_rng(156).normal(size=(s.d, s.d))
        z /= np.linalg.norm(z)
        assert (
            np.linalg.norm(
                spin_square(s) @ z.ravel()
                - fci.spin_op.contract_ss(z, n, (k, k)).ravel()
            )
            < 1e-12
        )
    save("broken_pair_check.csv", rows)


def matched_random():
    with open(HERE / "broken_pair.csv") as f:
        values = {
            (r["model"], r["method"]): float(r["total_Eh"]) for r in csv.DictReader(f)
        }
    rows = []
    for name, triplet in [("NaH", False), ("CuH", False), ("CuH", True)]:
        _, k, h, v, core = active_integrals(*MODELS[name])
        space = Space(h, v, k, triplet=triplet)
        seed = [int(space.candidate_diag().argmin())] if triplet else []
        pool = np.setdiff1d(np.arange(len(space.a)), seed)
        paired = values[name, "paired"]
        for rep in range(100):
            ids = (
                seed
                + np.random.default_rng(1800 + rep)
                .choice(pool, 64 - len(seed), replace=False)
                .tolist()
            )
            e = (
                eigh(space.matrix(ids), subset_by_index=[0, 0], eigvals_only=True)[0]
                + core
            )
            rows.append(
                dict(
                    model=name,
                    spin=int(triplet),
                    seed=1800 + rep,
                    total_Eh=e,
                    closed_pct=100 * (paired - e) / (paired - values[name, "full"]),
                )
            )
    save("broken_pair_matched_random.csv", rows)


if __name__ == "__main__":
    check()
    matched_random()
