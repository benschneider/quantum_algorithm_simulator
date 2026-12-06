"""Verify the H2 landscape through production Quantsim kernels and readout."""

import csv
from pathlib import Path
import sys
import subprocess
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
from run import build  # noqa: E402

IDENTITY = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
H = (X + Z) / np.sqrt(2)
SD = np.diag([1, -1j])
ops = np.array(
    [
        np.kron(a, b)
        for a, b in [
            (IDENTITY, IDENTITY),
            (IDENTITY, Z),
            (Z, IDENTITY),
            (Z, Z),
            (X, X),
            (Y, Y),
        ]
    ]
)
read = np.array([np.kron(r, r) for r in [IDENTITY, H, H @ SD]])
data = np.loadtxt(HERE / "h2_terms.csv", delimiter=",", skiprows=1)
mat = np.einsum("gd,dij->gij", data[:, 1:], ops).real
sector = mat[:, 1:3, 1:3]
eig, vec = np.linalg.eigh(sector)
theta = 2 * np.arctan2(vec[:, 1, 0], vec[:, 0, 0])
minima = (theta + np.pi) % (2 * np.pi) - np.pi
angles = np.r_[np.linspace(-np.pi, np.pi, 65), minima]
budgets = [256, 1024, 4096]


def acquire():
    with tempfile.TemporaryDirectory() as tmp:
        exe = build(Path(tmp), HERE / "h2_landscape.rs")
        return subprocess.run(
            [exe],
            input="".join(f"{t:.17g}\n" for t in angles),
            text=True,
            stdout=subprocess.PIPE,
            check=True,
        ).stdout


def state(t):
    return np.array(
        [np.zeros_like(t), np.cos(t / 2), np.sin(t / 2), np.zeros_like(t)]
    ).T


def write(name, rows):
    with (HERE / f"h2-landscape-{name}.csv").open("w") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check(raw):
    n = len(angles)
    p = np.full((n, 5, 2), np.nan)
    a = np.full((n, 3, 4), np.nan + 0j)
    bins = np.full((n, 3, 16, 3, 4), -1)
    routes = set()
    for line in raw.splitlines():
        typ, i, j, *args = line.split(",")
        i, j = int(i), int(j)
        if typ == "P":
            assert np.isnan(p[i, j]).all()
            p[i, j] = args
        elif typ == "A":
            assert np.isnan(a[i, j]).all()
            a[i, j] = np.array(args[1:], float).view(complex)
        else:
            assert typ == "S"
            plan, route, rep, seed, count, *v = args
            rep = int(rep)
            assert int(seed) == 8311 + (3 * i + j) * 16 + rep
            b = budgets.index(int(count))
            assert (bins[i, j, rep, b] == -1).all()
            bins[i, j, rep, b] = v
            routes.add((plan, route))
    assert (bins >= 0).all() and (np.diff(bins, axis=3) >= 0).all()
    assert (bins.sum(-1) == budgets).all()
    print("sampling routes", sorted(routes))
    x = state(angles)
    rounded = state(angles.astype("f4").astype(float))
    dx = np.stack([np.zeros(n), -x[:, 2] / 2, x[:, 1] / 2, np.zeros(n)], axis=1)
    target = np.einsum("sij,aj->asi", read, rounded)
    # Compare amplitudes up to global phase.
    phase = np.sum(target.conj() * a, axis=-1)
    amplitude_error = np.max(abs(a - target * (phase / abs(phase))[:, :, None]))
    term = np.einsum("ai,tij,aj->at", x, ops[1:], x).real
    deriv = 2 * np.einsum("ai,tij,aj->at", dx, ops[1:], x).real
    print(
        "amplitude error",
        amplitude_error,
        "term and derivative",
        np.max(abs(term - p[:, :, 0])),
        np.max(abs(deriv - p[:, :, 1])),
    )
    assert (
        amplitude_error < np.finfo(np.float32).eps
        and np.max(abs(term - p[:, :, 0])) < 1e-12
        and np.max(abs(deriv - p[:, :, 1])) < 1e-12
    )
    # Outcome scores include covariance of all terms measured together.
    parity = np.array([1, -1, -1, 1])
    scores = np.zeros((len(mat), 3, 4))
    scores[:, 0] = data[:, 2:5] @ np.stack([[1, -1, 1, -1], [1, 1, -1, -1], parity])
    scores[:, 1:] = data[:, 5:7, None] * parity
    prob = abs(a) ** 2
    bysetting = np.einsum("asj,gsj->gas", prob, scores)
    variance = np.maximum(
        0, np.einsum("asj,gsj->gas", prob, scores**2) - bysetting**2
    ).sum(-1)
    gate = bysetting.sum(-1) + data[:, 1, None]
    direct = np.einsum("ai,gij,aj->ga", x, mat, x)
    state_energy = np.einsum("ai,gij,aj->ga", a[:, 0].conj(), mat, a[:, 0]).real
    assert np.max(abs(prob.sum(-1) - 1)) < 1e-12
    assert np.max(abs(prob[16, 0] - prob[48, 0])) < 1e-12
    assert np.max(abs(gate[:, 48] - gate[:, 16] - 2 * data[:, 5:7].sum(-1))) < 2e-7
    direct32 = np.einsum("ai,gij,aj->ga", rounded, mat, rounded)
    planned = data[:, 2:] @ p[:, :, 0].T + data[:, 1, None]
    gradient = data[:, 2:] @ p[:, :, 1].T
    expected_grad = 2 * np.einsum("ai,gij,aj->ga", dx, mat, x)
    for what, err, tol in [
        ("energy", planned - direct, 1e-12),
        ("gradient", gradient - expected_grad, 1e-12),
        ("authored", gate - direct, 2e-7),
        ("rounded", gate - direct32, 2e-7),
        ("state", state_energy - direct, 2e-7),
        ("basis change", gate - state_energy, 1e-7),
    ]:
        print(what, abs(err).max())
        assert abs(err).max() < tol
    ids = np.arange(len(data))
    assert abs(eig[:, 0] - np.linalg.eigvalsh(mat)[:, 0]).max() < 1e-12
    assert abs(planned[ids, 65 + ids] - eig[:, 0]).max() < 1e-12
    print("prepared minimum", abs(state_energy[ids, 65 + ids] - eig[:, 0]).max())
    print("gate minimum", abs(gate[ids, 65 + ids] - eig[:, 0]).max())
    samples = (
        np.einsum("asrbj,gsj->garb", bins, scores) / budgets
        + data[:, 1, None, None, None]
    )
    points = []
    summary = []
    # Fit 64 distinct periodic grid points. Exclude duplicate endpoint and all reference angles.
    design = np.stack([np.ones(64), np.cos(angles[:64]), np.sin(angles[:64])], axis=1)
    fit = np.einsum("ia,garb->girb", np.linalg.pinv(design), samples[:, :64])
    chosen = np.arctan2(-fit[:, 2], -fit[:, 1])
    cs, sn = np.cos(chosen / 2), np.sin(chosen / 2)
    regret = (
        sector[:, 0, 0, None, None] * cs**2
        + 2 * sector[:, 0, 1, None, None] * cs * sn
        + sector[:, 1, 1, None, None] * sn**2
        - eig[:, 0, None, None]
    )
    delta = samples[:, :65] - gate[:, :65, None, None]
    for b, budget in enumerate(budgets):
        observed = np.sqrt(np.mean(delta[:, :, :, b] ** 2))
        predicted = np.sqrt(variance[:, :65].mean() / budget)
        print(
            budget,
            "rms/predicted",
            observed,
            predicted,
            "regret mean/max",
            regret[:, :, b].mean(),
            regret[:, :, b].max(),
        )
        assert 0.8 < observed / predicted < 1.2
        for g, dist in enumerate(data[:, 0]):
            summary.append(
                dict(
                    angstrom=dist,
                    shots_per_setting=budget,
                    minimum_angle=minima[g],
                    exact_minimum=eig[g, 0],
                    sample_at_minimum_mean=samples[g, 65 + g, :, b].mean(),
                    sample_at_minimum_sd=samples[g, 65 + g, :, b].std(ddof=1),
                    grid_rmse=np.sqrt(np.mean(delta[g, :, :, b] ** 2)),
                    predicted_grid_rmse=np.sqrt(variance[g, :65].mean() / budget),
                    fit_mean_excess=regret[g, :, b].mean(),
                    fit_max_excess=regret[g, :, b].max(),
                )
            )
    for g, dist in enumerate(data[:, 0]):
        for i in [*range(65), 65 + g]:
            points.append(
                dict(
                    angstrom=dist,
                    theta=angles[i],
                    point="grid" if i < 65 else "minimum",
                    direct=direct[g, i],
                    planned=planned[g, i],
                    gradient=gradient[g, i],
                    gate=gate[g, i],
                    prepared=state_energy[g, i],
                    sample4096_first=samples[g, i, 0, -1],
                    sample4096_mean=samples[g, i, :, -1].mean(),
                    sample4096_sd=samples[g, i, :, -1].std(ddof=1),
                    predicted4096_sd=np.sqrt(variance[g, i] / 4096),
                )
            )
    write("points", points)
    write("summary", summary)
    return direct, planned, samples


if __name__ == "__main__":
    import gzip

    path = HERE / "h2-landscape-raw.csv.gz"
    if "--replay" in sys.argv:
        raw = gzip.decompress(path.read_bytes()).decode()
    else:
        raw = acquire()
    check(raw)
    if "--replay" not in sys.argv:
        path.write_bytes(gzip.compress(raw.encode(), mtime=0))
