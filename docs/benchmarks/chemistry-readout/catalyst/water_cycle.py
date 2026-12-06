"""Fixed-geometry interaction cycle, molecular PtCl3(-) model. See WATER.md."""

from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from pyscf import ao2mo, fci, gto, lib, mcscf, scf

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
ACTIVE = BENCH / "chemistry-active-space"
sys.path[:0] = [str(BENCH / "mixed-boundary"), str(ACTIVE), str(HERE.parent)]
from run import build  # noqa: E402
from connected_bench import connected  # noqa: E402
from angle_workspace import AngleWorkspace  # noqa: E402

lib.num_threads(1)


def coordinates(e, w):
    atoms = [
        ("Pt", (0, 0, 0)),
        ("Cl", (-2.30, 0, 0)),
        ("Cl", (0, -2.30, 0)),
        ("Cl", (0, 2.30, 0)),
    ]
    for s in [-1, 1]:
        atoms.append(("C", (e, 0, s * 0.67)))
        for y in [-0.93, 0.93]:
            atoms.append(("H", (e, y, s * 1.21)))
    atoms.extend(
        [("O", (0, 0, w)), ("H", (0, -0.76, w + 0.59)), ("H", (0, 0.76, w + 0.59))]
    )
    return atoms


def geometry(e, w):
    mol = gto.M(
        atom=coordinates(e, w),
        basis="def2-svp",
        ecp={"Pt": "def2-svp"},
        charge=-1,
        spin=0,
        verbose=0,
    )
    mf = scf.RHF(mol).density_fit()
    mf.conv_tol = 1e-11
    mf.max_cycle = 100
    mf.kernel()
    if not mf.converged:
        mf = mf.newton().run()
    assert mf.converged, (e, w)
    return mf


def integrals(mf, n):
    # Exact integrals for the CAS, including the frozen-core contribution.
    ref = scf.RHF(mf.mol)
    ref.mo_coeff = mf.mo_coeff
    ref.mo_occ = mf.mo_occ
    cas = mcscf.CASCI(ref, n, n)
    h, core = cas.get_h1eff()
    eri = ao2mo.restore(1, cas.get_h2eff(), n)
    return np.ascontiguousarray(h), np.ascontiguousarray(eri), core


def points():
    return sorted(
        {(e, w) for far in (12.0, 24.0) for e in (2.0, far) for w in (2.8, 3.6, far)}
    )


def matrix(native, n, h, eri):
    masks = list(map(int, fci.cistring.make_strings(range(n), n // 2)))
    keys = [a | b << n for a in masks for b in masks]
    slots = {key: i for i, key in enumerate(keys)}
    column = connected(native, n, h, eri)
    m = np.zeros((len(keys), len(keys)))
    for j, key in enumerate(keys):
        dest, vals = column(key)
        m[[slots[int(k)] for k in dest], j] = vals
    order, ref = fci.direct_spin1.pspace(h, eri, n, (n // 2, n // 2), np=len(keys))
    assert np.array_equal(order, np.arange(len(keys)))
    assert np.max(np.abs(m - ref)) < 1e-10
    return m, ref


def prepare(worker, state, mode):
    work = AngleWorkspace(len(state))
    size = len(work.padded)
    frame = work.frame(state)
    times = []
    with subprocess.Popen(
        [worker, str(size.bit_length() - 1), mode],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
    ) as proc:
        assert proc.stdout.read(1) == b"R"
        for _ in range(24):
            proc.stdin.write(frame)
            proc.stdin.flush()
            raw = proc.stdout.read(16 + size * 16)
            assert len(raw) == 16 + size * 16
            times.append(np.frombuffer(raw, dtype="<f8", count=2).sum() * 1e6)
        z = np.frombuffer(raw, dtype="<c16", offset=16)
        assert np.max(np.abs(z.imag)) == 0
        proc.stdin.close()
        assert proc.wait() == 0
    return z.real, work.padded, np.median(times[3:])


def evaluate(worker, native, n, h, eri, core):
    from scipy.linalg import eigh

    m, ref = matrix(native, n, h, eri)
    _, v = eigh(m, subset_by_index=[0, 0])
    exact = np.linalg.eigvalsh(ref)[0]
    spin = fci.spin_op.spin_square(v[:, 0], n, (n // 2, n // 2))[0]
    row = dict(reference_hartree=float(core + exact), spin2=spin)
    for label in ("circuit", "ideal"):
        vec, target, row[label + "_us"] = prepare(worker, v[:, 0], label)
        x = vec[: len(m)]
        x = x / np.linalg.norm(x)
        energy = x @ m @ x
        row[label + "_hartree"] = float(core + energy)
        row[label + "_energy_error"] = abs(energy - exact)
        row[label + "_l2"] = np.linalg.norm(vec - target)
        row[label + "_residual"] = np.linalg.norm(ref @ x - energy * x)
    assert row["circuit_energy_error"] < 1e-8 and row["ideal_energy_error"] < 1e-10
    assert row["circuit_l2"] < 1e-4 and row["ideal_l2"] < 1e-10
    return row


def run(folder, source):
    import csv

    worker = build(folder, HERE.parent / "trial_worker.rs")
    native = folder / "connections.so"
    subprocess.run(
        [
            "rustc",
            "--edition=2021",
            "--crate-type=cdylib",
            "-O",
            ACTIVE / "connected.rs",
            "-o",
            native,
        ],
        check=True,
    )
    out = None
    for e, w, n, h, eri, core in source:
        row = dict(
            ethylene_A=e,
            water_A=w,
            orbitals=n,
            **evaluate(worker, native, n, h, eri, core),
        )
        if out is None:
            out = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            out.writeheader()
        out.writerow(row)


def generate():
    for e, w in points():
        mf = geometry(e, w)
        for n in (4, 6):
            yield e, w, n, *integrals(mf, n)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp), generate())
