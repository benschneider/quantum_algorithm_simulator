"""Compile a measurement and compare its information with state tangents."""

import csv
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hermitian import mixed, np
from check_reference import state
from windows import windows


def compile_plan(prog, npar, points=None):
    (tmp / "g").write_text(prog)
    args = [exe, tmp / "g", str(npar)]
    if points is not None:
        (tmp / "p").write_text("\n".join(" ".join(map(str, v)) for v in points))
        args.append(tmp / "p")
    lines = iter(subprocess.check_output(args, text=True).splitlines())
    build = float(next(lines)) / 1e6
    desc = next(lines)
    if desc == "-1":
        return None
    nu, ny, nr = map(int, desc.split())
    undo = [next(lines) for _ in range(nu)]
    ys = [int(next(lines)) for _ in range(ny)]
    masks = []
    coeff = np.zeros((nr, npar))
    for r in range(nr):
        mask, *vs = next(lines).split()
        masks.append(int(mask, 16))
        for j, v in zip(vs[::2], vs[1::2], strict=True):
            coeff[r, int(j)] = float(v)
    moments = None
    if points is not None:
        moments = np.array([list(map(float, line.split())) for line in lines]).reshape(
            1 << nr, len(points), npar + 1
        )
    return build, undo, ys, masks, coeff, moments


def qfi(v):
    psi, d = v[0], v[1:]
    overlap = d.conj() @ psi
    return 4 * (d.conj() @ d.T - np.outer(overlap, overlap.conj())).real


def cfi(p, dp):
    assert p.min() > 0
    return (dp.T / p) @ dp


def walsh(masks, n):
    return np.array(
        [[1 - 2 * ((x & y).bit_count() % 2) for x in masks] for y in range(1 << n)]
    )


def small():
    out.writerow(
        "n rotations seed accepted undo y parities qrank cfi_error score_error min_probability".split()
    )
    for n in (4, 6, 9):
        for count in (3, 6, 10):
            for seed in range(24001, 24017):
                prog = mixed(n, count, seed)
                plan = compile_plan(prog, 4)
                if plan is None:
                    out.writerow([n, count, seed, 0, *[""] * 7])
                    continue
                _, undo, ys, masks, coeff, _ = plan
                post = "\n".join(
                    [
                        prog,
                        *undo,
                        *[f"D {i}" for i in ys],
                        *[f"H {i}" for i in range(n)],
                    ]
                )
                maxerr = 0
                minp = 1
                for j, p in enumerate(
                    [
                        np.zeros(4),
                        np.array([0.13, -0.21, 0.04, 0.17]),
                        np.array([0.45, 0.62, -0.38, -0.51]),
                    ]
                ):
                    q = qfi(state(prog, p))
                    v = state(post, p)
                    pr = abs(v[0]) ** 2
                    minp = min(minp, pr.min())
                    dp = 2 * (v[0].conj() * v[1:]).real.T
                    err = np.max(abs(cfi(pr, dp) - q))
                    maxerr = max(maxerr, err)
                    assert err < 1e-10
                    if j == 0:
                        assert np.max(abs(q - coeff.T @ coeff)) < 1e-11
                        rank = np.linalg.matrix_rank(q, tol=1e-10)
                        serr = np.max(abs(dp / pr[:, None] - walsh(masks, n) @ coeff))
                        assert serr < 1e-10
                out.writerow(
                    [
                        n,
                        count,
                        seed,
                        1,
                        len(undo),
                        len(ys),
                        len(masks),
                        rank,
                        maxerr,
                        serr,
                        minp,
                    ]
                )


def edge_state(pulses, p):
    # Orthonormal ordered products K0^x0 ... Km^xm of K=-iP on
    # the maximally mixed half's purification. Ki^2=-I, adjacent
    # generators anticommute. This reference needs no readout masks.
    m = len(p)
    x = np.arange(1 << m)
    v = np.zeros((m + 1, 1 << m))
    v[0, 0] = 1
    for j, scale in pulses:
        dest = x ^ (1 << j)
        sign = 1 - 2 * ((x >> j) & 1)
        if j:
            sign *= 1 - 2 * ((x >> (j - 1)) & 1)
        w = np.empty_like(v)
        w[:, dest] = sign * v
        a = scale * p[j] / 2
        co, si = np.cos(a), np.sin(a)
        t = co * v + si * w
        t[j + 1] += scale / 2 * (co * w[0] - si * v[0])
        v = t
    return v


def independent_echo(n, m, seed):
    program, (_, _, pulses), _ = windows(n, m, 2, seed)
    counts = np.bincount([j for j, _, _ in pulses])
    pulses = [(j, 1.0 / counts[j]) for j, _, _ in pulses]
    it = iter(pulses)
    lines = []
    for line in program.splitlines():
        if line.startswith("R "):
            j, scale = next(it)
            line = f"R {j} {scale} " + line.split(" ", 3)[-1]
        lines.append(line)
    return "\n".join(lines), pulses


def wide():
    out.writerow(
        "n seed gates rotations build_ms y_wires max_parity_weight x_rank xy_rank cfi_error min_probability tv_xy tv_z shots runs bias_rms rmse sign_accuracy".split()
    )
    m = 8
    theta = np.array([0.04, -0.065, 0.08, 0.055, -0.075, 0.05, -0.045, -0.07])
    pts = [np.zeros(8), theta, -theta, theta * 4]
    w = walsh(range(1 << m), m)
    for n, seed in [(64, 311), (256, 809), (1024, 1259), (8192, 1831)]:
        prog, pulses = independent_echo(n, m, seed)
        times = [compile_plan(prog, m)[0] for _ in range(5)]
        _, undo, ys, masks, coeff, mom = compile_plan(prog, m, pts)
        assert not undo and len(masks) == m
        ymask = sum(1 << i for i in ys)
        xcoeff = coeff.copy()
        for i, mask in enumerate(masks):
            if (mask & ymask).bit_count() % 2:
                xcoeff[i] = 0
        joint = (w @ mom.reshape(256, -1) / 256).reshape(256, len(pts), m + 1)
        scores = w[:, 1 << np.arange(m)] @ coeff
        assert np.max(abs(joint[:, 0, 1:] / joint[:, 0, :1] - scores)) < 1e-12
        assert np.max(abs(coeff.T @ coeff - np.eye(m))) < 1e-12
        err = 0
        for j, p in enumerate(pts):
            pr = joint[:, j, 0]
            assert abs(pr.sum() - 1) < 1e-12
            diff = cfi(pr, joint[:, j, 1:]) - qfi(edge_state(pulses, p))
            err = max(err, np.max(abs(diff)))
        assert err < 1e-11
        # Distinct edge products have distinct flip patterns in this
        # family. Computational probabilities are their squared norms.
        z0, z1 = [edge_state(pulses, p)[0] ** 2 for p in (theta, -theta)]
        tvz = np.sum(abs(z0 - z1)) / 2
        pr = joint[:, 1, 0]
        tv = np.sum(abs(pr - joint[:, 2, 0])) / 2
        bias = np.sqrt(np.mean((pr @ scores - theta) ** 2))
        for shots in (1024, 4096, 16384):
            rng = np.random.default_rng(seed + shots)
            est = rng.multinomial(shots, pr, size=512) @ scores / shots
            rmse = np.sqrt(np.mean((est - theta) ** 2))
            acc = np.mean(np.sign(est) == np.sign(theta))
            out.writerow(
                [
                    n,
                    seed,
                    len(prog.splitlines()) - 2,
                    len(pulses),
                    statistics.median(times),
                    len(ys),
                    max(mask.bit_count() for mask in masks),
                    np.linalg.matrix_rank(xcoeff),
                    np.linalg.matrix_rank(coeff),
                    err,
                    joint[:, :, 0].min(),
                    tv,
                    tvz,
                    shots,
                    512,
                    bias,
                    rmse,
                    acc,
                ]
            )
            sys.stdout.flush()


def ladder():
    m = 8
    r = m + 1
    prefix = [f"H {j}" for j in range(r)] + [f"C {j} {r + j}" for j in range(r)]
    order = [e for j in range(m - 1) for _ in range(2) for e in (j, j + 1)]
    pulses = [(j, 1 / order.count(j)) for j in order]
    prog = "\n".join(
        [
            str(2 * r),
            "Z0",
            *prefix,
            *[f"R {j} {scale} X{j} Z{j + 1}" for j, scale in pulses],
            *reversed(prefix),
        ]
    )
    return prog, pulses


def noise():
    out.writerow(
        "layout wires gates y_wires max_parity_weight flip_rate min_fi_zero max_fi_zero tv_opposite shots runs rmse sign_accuracy all_signs".split()
    )
    theta = np.array([0.04, -0.065, 0.08, 0.055, -0.075, 0.05, -0.045, -0.07])
    pts = [np.zeros(8), theta, -theta, 4 * theta]
    w = walsh(range(256), 8)
    for name, (prog, pulses) in [
        ("ladder", ladder()),
        ("scrambled", independent_echo(8192, 8, 1831)),
    ]:
        _, undo, ys, masks, coeff, mom = compile_plan(prog, 8, pts)
        assert not undo and len(masks) == 8
        weights = [0]
        for mask in masks:
            weights += [x ^ mask for x in weights]
        assert len(set(weights)) == 256
        weights = np.array([x.bit_count() for x in weights])
        for rate in (0.0, 0.001, 0.01, 0.03, 0.05):
            # Independent bit flips damp a moment by its physical weight.
            attenuation = (1 - 2 * rate) ** weights
            factors = attenuation[1 << np.arange(8)]
            joint = (w @ (mom.reshape(256, -1) * attenuation[:, None]) / 256).reshape(
                256, 4, 9
            )
            f = cfi(joint[:, 0, 0], joint[:, 0, 1:])
            theoretical = coeff.T @ np.diag(factors * factors) @ coeff
            assert np.max(abs(f - theoretical)) < 1e-12
            if not rate:
                for j, p in enumerate(pts):
                    assert (
                        np.max(
                            abs(
                                cfi(joint[:, j, 0], joint[:, j, 1:])
                                - qfi(edge_state(pulses, p))
                            )
                        )
                        < 1e-12
                    )
            # Stable bounds on ideal-point information from exact attenuation.
            least, most = float(factors.min() ** 2), float(factors.max() ** 2)
            tv = np.sum(abs(joint[:, 1, 0] - joint[:, 2, 0])) / 2
            shots, runs = 4096, 512
            rng = np.random.default_rng(24919)
            scores = w[:, 1 << np.arange(8)] @ coeff
            # Raw zero-point score estimator, no noise inversion.
            est = rng.multinomial(shots, joint[:, 1, 0], size=runs) @ scores / shots
            good = np.sign(est) == np.sign(theta)
            out.writerow(
                [
                    name,
                    prog.splitlines()[0],
                    len(prog.splitlines()) - 2,
                    len(ys),
                    max(x.bit_count() for x in masks),
                    rate,
                    least,
                    most,
                    tv,
                    shots,
                    runs,
                    np.sqrt(np.mean((est - theta) ** 2)),
                    good.mean(),
                    good.all(axis=1).mean(),
                ]
            )


def blind():
    # Each of 256 sign vectors twice, with independent magnitudes.
    rng = np.random.default_rng(25303)
    prog, pulses = ladder()
    patterns = walsh([1 << i for i in range(8)], 8)
    patterns = np.tile(patterns, (2, 1))
    rng.shuffle(patterns)
    points = patterns * rng.uniform(0.03, 0.09, (512, 8))
    _, _, _, masks, coeff, mom = compile_plan(prog, 8, points)
    w = walsh(range(256), 8)
    scores = w[:, 1 << np.arange(8)] @ coeff
    weights = [0]
    for mask in masks:
        weights += [x ^ mask for x in weights]
    weights = np.array([x.bit_count() for x in weights])
    # Explicitly check the Z distribution across all signs at fixed sizes.
    mags = np.linspace(0.03, 0.09, 8)
    z0 = edge_state(pulses, mags)[0] ** 2
    for signs in patterns:
        assert np.array_equal(edge_state(pulses, mags * signs)[0] ** 2, z0)
    out.writerow(
        "rate shots trials individual_correct total_offsets all_correct rmse_rad".split()
    )
    for rate in (0.0, 0.01, 0.03, 0.05):
        pr = (w @ (((1 - 2 * rate) ** weights)[:, None] * mom[:, :, 0]) / 256).T
        assert np.min(pr) > 0 and np.max(abs(pr.sum(axis=1) - 1)) < 1e-12
        for shots in (1024, 4096, 16384):
            est = np.array([rng.multinomial(shots, p) @ scores / shots for p in pr])
            good = np.sign(est) == patterns
            out.writerow(
                [
                    rate,
                    shots,
                    len(points),
                    good.sum(),
                    good.size,
                    good.all(axis=1).sum(),
                    np.sqrt(np.mean((est - points) ** 2)),
                ]
            )


if __name__ == "__main__":
    exe = sys.argv[1]
    out = csv.writer(sys.stdout, lineterminator="\n")
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        {"small": small, "wide": wide, "noise": noise, "blind": blind}[sys.argv[2]]()
