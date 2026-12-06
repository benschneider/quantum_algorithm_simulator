"""Budgeted gas-phase MgO electron affinity from two calculated curves."""

import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
from time import perf_counter, sleep

HERE = Path(__file__).resolve().parent
LIMIT = 4_000_000_000
SECONDS = 10
GRID = (1.70, 1.76, 1.82, 1.88)
THREADS = {
    k: "1"
    for k in (
        "VECLIB_MAXIMUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
    )
}


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
        1 if sys.platform == "darwin" else 1024
    )


def search(ca, tree):
    import numpy as np
    from scipy.optimize import minimize
    from pyscf import fci

    n, ne = ca.ncas, ca.nelecas
    h, core = ca.get_h1eff()
    eri = ca.get_h2eff()
    sym = ca.mo_coeff.orbsym[ca.ncore : ca.ncore + n]

    def irreps(k):
        strings = fci.cistring.make_strings(range(n), k)
        return np.bitwise_xor.reduce(
            ((strings[:, None] >> np.arange(n)) & 1) * sym, axis=1
        )

    mask = irreps(ne[0])[:, None] == irreps(ne[1])
    diag = fci.direct_spin1.make_hdiag(h, eri, n, ne).ravel()
    diag[~mask.ravel()] = np.inf
    d = int(mask.sum())
    addr, m = fci.direct_spin1.pspace(h, eri, n, ne, hdiag=diag, np=d)
    assert mask.ravel()[addr].all()
    idx = np.argmin(m.diagonal())
    order = np.arange(d)
    order[0], order[idx] = idx, 0
    addr = addr[order]
    m = m[np.ix_(order, order)]
    base = m[0, 0]
    m.flat[:: d + 1] -= base
    size = 1 << (d - 1).bit_length()
    scale = 2.0 ** (0.5 * np.floor(np.log2(np.arange(1, size))))

    def fun(z):
        a = np.pi / 2 + scale * z
        x = tree.mix(tree.state(a))
        y = x.copy()
        y[:d] = m @ x[:d]
        norm = x @ x
        e = x @ y / norm
        return e, scale * tree.grad(a, tree.mix(2 * (y - e * x) / norm))

    res = minimize(
        fun,
        np.zeros(size - 1),
        jac=True,
        method="L-BFGS-B",
        options=dict(maxiter=300, ftol=1e-15, gtol=1e-9),
    )
    x = tree.mix(tree.state(np.pi / 2 + scale * res.x))[:d]
    x /= np.linalg.norm(x)
    ci = np.zeros(mask.shape)
    ci.ravel()[addr] = x
    op = fci.direct_spin1.absorb_h1e(h, eri, n, ne, 0.5)
    y = np.asarray(fci.direct_spin1.contract_2e(op, ci, n, ne))
    e = float(np.sum(y * ci))
    residual = float(np.linalg.norm(y - e * ci))
    spin = float(fci.spin_op.spin_square(ci, n, ne)[0])
    diff = e + core - ca.e_tot
    overlap = abs(float(np.sum(ci * np.asarray(ca.ci))))
    assert (
        residual < 1e-6
        and abs(diff) < 1e-8
        and overlap > 0.999999
        and abs(spin - (0.75 if ne[0] != ne[1] else 0)) < 1e-7
    ), (residual, diff, overlap, spin)
    return ci, dict(
        active_Eh=e + core,
        dim=d,
        nfev=int(res.nfev),
        residual_Eh=residual,
        spin_square=spin,
        cas_diff_Eh=diff,
        overlap=overlap,
    )


def point(bridge, basis, n, q, r):
    from pyscf import gto, scf, mcscf, mrpt
    from variational import Tree

    t = perf_counter()
    mol = gto.M(
        atom=f"Mg 0 0 0; O 0 0 {r}",
        unit="Angstrom",
        basis=basis,
        spin=q,
        charge=-q,
        symmetry="C2v",
        verbose=0,
        max_memory=300,
    )
    mf = scf.ROHF(mol) if q else scf.RHF(mol)
    df = basis.endswith("tz")
    aux = "def2-universal-jkfit"
    if df:
        mf = mf.density_fit(auxbasis=aux)
    mf.irrep_nelec = (
        {"A1": (7, 6), "B1": (2, 2), "B2": (2, 2)}
        if q
        else {"A1": 12, "B1": 4, "B2": 4}
    )
    mf.run(conv_tol=1e-10)
    assert mf.converged
    ne = 8 if n == 8 else 6
    composite = os.environ.get("MGO_METHOD", "nevpt") == "composite"
    ca = (mcscf.CASCI if composite else mcscf.CASSCF)(mf, n, ne + q)
    if composite:
        assert n == 8
        ca.canonicalization = False
    ca.fcisolver.wfnsym = "A1"
    ca.natorb = not composite
    ca.conv_tol = 1e-9
    ca.fcisolver.conv_tol = 1e-12
    orbs = ca.sort_mo_by_irrep(
        {"A1": n - 4, "B1": 2, "B2": 2}, {"A1": (20 - ne) // 2 - 2, "B1": 1, "B2": 1}
    )
    ca.kernel(orbs)
    assert ca.converged, (q, r)
    setup = perf_counter() - t
    ci, info = search(ca, Tree(bridge))
    opt = perf_counter() - t - setup
    if composite:
        import numpy as np
        from pyscf import cc

        # CAS orbitals are a permutation of the canonical mean-field orbitals.
        sub = orbs[:, ca.ncore : ca.ncore + n]
        overlap = abs(mf.mo_coeff.T @ mf.get_ovlp() @ sub)
        assert np.min(overlap.max(axis=0)) > 1 - 1e-9
        keep = set(overlap.argmax(axis=0))
        assert len(keep) == n and set(range(6, 10 + q)) <= keep and min(keep) >= 6

        def energy(frozen):
            model = cc.CCSD(mf, frozen=frozen)
            model.run(conv_tol=1e-10, conv_tol_normt=1e-8, max_cycle=100)
            assert model.converged
            return model.e_tot + model.ccsd_t()

        small = energy(sorted(set(range(mol.nao_nr())) - keep))
        large = energy(6)
        info.update(
            cc_active_Eh=small,
            cc_valence_Eh=large,
            active_indices=sorted(map(int, keep)),
        )
        corr = large - small
    else:
        perturb = mrpt.NEVPT(ca)
        perturb.canonicalized = True
        perturb.ci = ci
        corr = perturb.kernel()
    print(
        json.dumps(
            dict(
                charge=-q,
                r_A=r,
                orbitals=mol.nao_nr(),
                **info,
                correction_Eh=corr,
                total_Eh=info["active_Eh"] + corr,
                setup_s=setup,
                search_s=opt,
                correction_s=perf_counter() - t - setup - opt,
                peak_bytes=peak(),
            )
        )
    )


def fit(points, key):
    import numpy as np
    from numpy.polynomial import Polynomial
    from scipy.constants import physical_constants, h, c, atomic_mass, electron_volt

    eh = physical_constants["Hartree energy"][0]
    mu = atomic_mass / (1 / 23.9850417 + 1 / 15.9949146)
    out = {}
    curves = []
    for q, label in [(0, "neutral"), (-1, "anion")]:
        rows = [p for p in points if p["charge"] == q]
        r = [p["r_A"] for p in rows]
        v = [p[key] for p in rows]
        f = Polynomial.fit(r, v, min(3, len(r) - 1))
        roots = [
            x.real
            for x in f.deriv().roots()
            if abs(x.imag) < 1e-10
            and min(r) < x.real < max(r)
            and f.deriv(2)(x.real) > 0
        ]
        if len(roots) != 1:
            return None
        x = roots[0]
        # Polish the small root when the cubic term is near zero.
        x -= f.deriv()(x) / f.deriv(2)(x)
        w = np.sqrt(f.deriv(2)(x) * eh / (1e-20 * mu)) / (2 * np.pi * c * 100)
        curves.append((f, x, w))
        out[label + "_re_A"] = x
        out[label + "_cm"] = w
    (f, x, w), (g, y, u) = curves
    ad = (f(x) - g(y)) * eh / electron_volt
    zpe = 0.5 * h * c * 100 * (w - u) / electron_volt
    return dict(
        **out,
        electronic_eV=ad,
        zpe_delta_eV=zpe,
        affinity_eV=ad + zpe,
        vertical_eV=(f(y) - g(y)) * eh / electron_volt,
    )


def calculate(bridge, basis, n, grid):
    import psutil

    # Timer starts before launching any scientific workers.
    procs = []
    monitor = psutil.Process()
    start = perf_counter()
    rss = 0
    peaks = {}
    try:
        for r in grid:
            for q in (0, 1):
                p = subprocess.Popen(
                    [
                        sys.executable,
                        __file__,
                        "point",
                        str(bridge),
                        basis,
                        str(n),
                        str(q),
                        str(r),
                    ],
                    env={**os.environ, **THREADS},
                    stdout=subprocess.PIPE,
                )
                procs.append((p, psutil.Process(p.pid)))
        while True:
            current = monitor.memory_info().rss
            live = False
            for p, proc in procs:
                if p.returncode is None:
                    pid, st, usage = os.wait4(p.pid, os.WNOHANG)
                    if pid:
                        peaks[pid] = usage.ru_maxrss * (
                            1 if sys.platform == "darwin" else 1024
                        )
                        p.returncode = os.waitstatus_to_exitcode(st)
                status = p.returncode
                if status is None:
                    live = True
                    try:
                        current += proc.memory_info().rss
                    except psutil.NoSuchProcess:
                        pass
                elif status != 0:
                    raise RuntimeError("point failed")
            rss = max(rss, current)
            if perf_counter() - start >= SECONDS or rss > LIMIT:
                raise TimeoutError((perf_counter() - start, rss))
            if not live:
                break
            sleep(0.01)
        points = [json.loads(p.stdout.read()) for p, _ in procs]
        results = {key: fit(points, key) for key in ("active_Eh", "total_Eh")}
        assert results["total_Eh"] is not None, points
        if "cc_valence_Eh" in points[0]:
            results["cc_valence_Eh"] = fit(points, "cc_valence_Eh")
        bound = peak() + sum(
            max(pt["peak_bytes"], peaks[p.pid]) for pt, (p, _) in zip(points, procs)
        )
        elapsed = perf_counter() - start
        assert elapsed <= SECONDS and bound <= LIMIT, (elapsed, bound)
        return dict(
            method=os.environ.get("MGO_METHOD", "nevpt"),
            basis=basis,
            active=n,
            seconds=elapsed,
            sampled_bytes=rss,
            peak_bound_bytes=bound,
            points=points,
            results=results,
        )
    finally:
        for p, _ in procs:
            if p.poll() is None:
                p.kill()
        for p, _ in procs:
            p.wait()
            p.stdout.close()


if __name__ == "__main__":
    if sys.argv[1:2] == ["point"]:
        point(
            sys.argv[2],
            sys.argv[3],
            int(sys.argv[4]),
            int(sys.argv[5]),
            float(sys.argv[6]),
        )
    else:
        with tempfile.TemporaryDirectory() as tmp:
            if len(sys.argv) > 3:
                bridge = Path(sys.argv[3]).resolve()
            else:
                from water_cycle import build

                bridge = build(
                    Path(tmp), HERE / "pullback.rs", rustc_args=("--crate-type=cdylib",)
                )
            grid = tuple(map(float, sys.argv[4:])) or GRID
            print(
                json.dumps(
                    calculate(bridge, sys.argv[1], int(sys.argv[2]), grid), indent=2
                )
            )
