"""Transfer fixed-count evaluation to paired orbitals and connected CZ layers."""

import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator
from pyscf import ao2mo, fci, gto, lib, mcscf, scf

from excitation_input import HERE, save


def graphs(n, k):
    all_edges = set(itertools.combinations(range(n), 2))
    ring = {(i, i + 1) for i in range(n - 1)} | {(0, n - 1)}
    cut = {(i, j) for i, j in all_edges if i < n // 2 <= j}
    rng = np.random.default_rng(543)
    random = ring | {e for e in sorted(all_edges - ring) if rng.random() < 0.5}
    return {
        "ring": ring,
        "complement": all_edges - ring,
        "toggled": ring ^ cut,
        "control": ring | ({(i, i) for i in range(n // 2)} if k % 2 == 0 else set()),
        "random": random,
    }


def active_integrals(atom, frozen):
    mol = gto.M(atom=atom, basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-12)
    assert mf.converged
    n = mf.mo_coeff.shape[1] - frozen
    k = mol.nelec[0] - frozen
    assert mol.nelec == (k + frozen, k + frozen)
    ca = mcscf.CASCI(mf, n, 2 * k)
    h, core = ca.get_h1eff()
    v = ao2mo.restore(1, ca.get_h2eff(), n)
    return n, k, h, v, core


def molecule(atom, frozen):
    n, k, h, v, core = active_integrals(atom, frozen)
    terms = [(0, 0, 0, core)]
    for i in range(n):
        a = 1 << i
        terms.append((a, a, a, 2 * h[i, i] + v[i, i, i, i]))
        for j in range(i):
            b = 1 << j
            m = a | b
            terms.append((m, m, m, 4 * v[i, i, j, j] - 2 * v[i, j, j, i]))
            terms.append((m, a, b, 2 * v[i, j, i, j]))

    # Explicit full fixed-Ms determinant space. Equal alpha and beta
    # strings define the paired subspace. No paired integrals in this path.
    strings = fci.cistring.make_strings(range(n), k)
    bits = (strings[:, None] >> np.arange(n)) % 2
    op = fci.direct_spin1.absorb_h1e(h, v, n, (k, k), 0.5)

    def reference(ps, edges):
        signs = np.ones(len(bits))
        for i, j in edges:
            signs *= 1 - 2 * bits[:, i] * bits[:, j]
        rows = []
        for theta in ps:
            s, c = np.sin(theta / 2), np.cos(theta / 2)
            factors = np.where(bits, s, c)
            x = signs * factors.prod(axis=1)
            norm = np.linalg.norm(x)
            x /= norm
            dx = np.column_stack(
                [
                    signs
                    * np.delete(factors, i, axis=1).prod(axis=1)
                    * np.where(bits[:, i], c[i], -s[i])
                    / (2 * norm)
                    for i in range(n)
                ]
            )
            hv = np.asarray(
                fci.direct_spin1.contract_2e(op, np.diag(x), n, (k, k))
            ).diagonal()
            e = x @ hv
            rows.append(np.r_[e + core, 2 * (hv - e * x) @ dx])
        return np.array(rows)

    # Compare the complete paired subspace with full CI in the same
    # active orbitals. This diagnostic is independent of trial optimization.
    d = len(strings)

    def apply(x):
        return np.asarray(fci.direct_spin1.contract_2e(op, x, n, (k, k)))

    m = np.zeros((d, d))
    for mask, row, col, w in terms[1:]:
        j = np.flatnonzero(strings & mask == col)
        i = np.searchsorted(strings, strings[j] ^ col ^ row)
        m[i, j] += w * 0.5
        m[j, i] += w * 0.5
    e, u = np.linalg.eigh(m)
    paired_residual = np.linalg.norm(
        apply(np.diag(u[:, 0])).diagonal() - e[0] * u[:, 0]
    )
    assert paired_residual < 1e-9
    solver = fci.direct_spin1.FCI()
    solver.conv_tol = 1e-13
    solver.max_cycle = 150
    solver.max_space = 40
    ef, x = solver.kernel(h, v, n, (k, k))
    assert solver.converged
    full = LinearOperator(
        (d * d, d * d), matvec=lambda a: apply(a.reshape(d, d)).ravel(), dtype=float
    )
    e2, x2 = eigsh(
        full,
        k=1,
        which="SA",
        tol=1e-12,
        v0=np.random.default_rng(78).normal(size=d * d),
    )
    energies = [ef, e2[0]]
    residuals = [
        np.linalg.norm(apply(x) - ef * np.asarray(x)),
        np.linalg.norm(full @ x2[:, 0] - e2[0] * x2[:, 0]),
    ]
    assert abs(energies[0] - energies[1]) < 1e-9 and max(residuals) < 1e-6, (
        atom,
        energies,
        residuals,
    )
    model = dict(
        n=n,
        k=k,
        frozen=frozen,
        paired_dimension=d,
        full_dimension=d * d,
        paired_Eh=e[0] + core,
        full_Eh=min(energies) + core,
        gap_Eh=e[0] - min(energies),
        paired_residual_Eh=paired_residual,
        full_residual_Eh=max(residuals),
        solver_diff_Eh=abs(energies[0] - energies[1]),
    )
    return n, k, terms, reference, model


def run(worker, path):
    lib.num_threads(1)
    summary = []
    times = []
    models = []
    for name, atom in [
        ("N2", "N 0 0 0; N 0 0 1.10"),
        ("F2", "F 0 0 0; F 0 0 1.42"),
        ("NaH", "Na 0 0 0; H 0 0 1.89"),
        ("CuH", "Cu 0 0 0; H 0 0 1.46"),
        ("ring64", None),
    ]:
        if atom:
            n, k, terms, ref, model = molecule(atom, 9 if name == "CuH" else 0)
            models.append(dict(model=name, **model))
        else:
            n, k, terms = 64, 3, []
        ps = np.random.default_rng(712 + k).normal(
            2 * np.arcsin(np.sqrt(k / n)), 0.4, (32, n)
        )
        ps[0] = np.pi / 2
        ps[1] = 0.0
        ps[1, :k] = np.pi
        ps.astype("<f8").tofile(path / "angles")

        def call(mode):
            info, res = json.loads(
                subprocess.check_output(
                    [
                        worker,
                        str(n),
                        str(k),
                        mode,
                        path / "angles",
                        "product",
                        path / "input",
                    ]
                )
            )
            return info, np.array([[a, *g] for a, g in res])

        results = {}
        for label, edges in graphs(n, k).items():
            (path / "input").write_text(json.dumps([sorted(edges), terms]))
            check = ref(ps, edges) if atom else call("sparse")[1]
            measures = []
            for rep in range(5):
                info, y = call("normalized" if atom else "count")
                assert check.shape == y.shape == (32, n + 1)
                err = abs(check - y)
                assert err.max() < 1e-10, (name, label, err.max())
                assert info["local"] == 2 * n
                assert np.array_equal(y, results.setdefault(label, y))
                m = dict(
                    model=name,
                    n=n,
                    k=k,
                    paired_or_site_addresses=math.comb(n, k),
                    graph=label,
                    gates=len(edges),
                    values=info["values"],
                    setup_ms=info["setup_ms"],
                    us=info["single_us"],
                    rss_MiB=info["rss_MiB"],
                    energy_error=err[:, 0].max(),
                    gradient_error=err[:, 1:].max(),
                    change_from_ring=np.max(abs(y[:, 0] - results["ring"][:, 0])),
                )
                times.append(dict(rep=rep, **m))
                measures.append(m)
            m = dict(measures[0])
            for key in ("setup_ms", "us", "rss_MiB"):
                m[key] = np.median([r[key] for r in measures])
            summary.append(m)
        assert np.array_equal(results["ring"], results["complement"])
        assert np.array_equal(results["toggled"], results["control"])
        assert np.max(abs(results["ring"][:, 0] - results["random"][:, 0])) > 1e-8
    save("excitation_phase_models.csv", models)
    save("excitation_phase.csv", summary)
    save("excitation_phase_times.csv", times)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        if len(sys.argv) > 1:
            worker = Path(sys.argv[1]).resolve()
        else:
            sys.path.insert(0, str(HERE.parents[1] / "mixed-boundary"))
            from run import build

            worker = build(
                path, HERE / "excitation_input.rs", extra_crates=("libc", "serde_json")
            )
        run(worker, path)
