"""Separate coherent generator aliases with computational probe inputs."""

import ast
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

import study
from study import np


def schedule(prog, params):
    f = study.tmp / "g"
    f.write_text(prog)
    lines = subprocess.check_output(
        [study.exe, f, str(params), "schedule"], text=True
    ).splitlines()
    ns, settings, labels, group = map(int, lines[0].split())
    prep = [ast.literal_eval(line) for line in lines[1:]]
    assert len(prep) == settings and not prep[0]
    return ns, labels, group, prep


def prepare(prog, wires):
    lines = prog.splitlines()
    return "\n".join(lines[:2] + [f"X {i}" for i in wires] + lines[2:])


def ladder():
    prog, pulses = study.ladder()
    lines = prog.splitlines()
    k = next(i for i, line in enumerate(lines) if line.startswith("R ")) + len(pulses)
    lines[k:k] = [
        f"R {j + 8} {scale} X{j + 9} Z{j + 10}" for j, scale in reversed(pulses)
    ]
    return "\n".join(lines)


def get(prog, prep, points):
    rows = []
    for wires in prep:
        _, undo, ys, masks, coeff, mom = study.compile_plan(
            prepare(prog, wires), 16, points
        )
        assert undo == [f"X {w}" for w in reversed(wires)]
        assert len(ys) == 8 and len(masks) == 8
        weights = [0]
        for mask in masks:
            weights += [v ^ mask for v in weights]
        rows.append((coeff, np.array([v.bit_count() for v in weights]), mom))
    return rows


def reduced(wires):
    # After undoing Bell preparation, edge j flips lower j and upper j+1.
    # A virtual qubit labels that pair. The top generator's Z reads the
    # previous virtual bit and the bottom generator's Z reads the next.
    _, seq = study.ladder()
    for j, k in seq:
        yield j, j - 1, j, -k if j in wires else k
    for j, k in reversed(seq):
        yield j, j + 1, j + 8, -k if j + 10 in wires else k


def dense(wires, p):
    lines = ["8", "Z0"]
    for j, neighbor, slot, scale in reduced(wires):
        lines.append(
            f"R {slot} {scale} X{j}" + (f" Z{neighbor}" if 0 <= neighbor < 8 else "")
        )
    lines.extend(f"D {j}" for j in range(8))
    lines.extend(f"H {j}" for j in range(8))
    return study.state("\n".join(lines), p)


def check():
    prog = ladder()
    t, labels, group, prep = schedule(prog, 16)
    assert labels == 16 and group == len(prep) == 2
    a = np.linspace(0.03, 0.09, 8) * np.array([1, -1] * 4)
    points = [
        np.zeros(16),
        np.r_[a, np.zeros(8)],
        np.r_[np.zeros(8), a],
        np.r_[a, -1.5 * a],
        np.linspace(-0.31, 0.52, 16),
    ]
    rows = get(prog, prep, points)
    w = study.walsh(range(256), 8)
    out.writerow(
        "setting wires rank_zero tv_top_only_vs_bottom_only max_prob_error max_derivative_error max_fisher_error".split()
    )
    for i, (c, _, mom) in enumerate(rows):
        joint = (w @ mom.reshape(256, -1) / 256).reshape(256, len(points), 17)
        assert np.max(abs(joint[:, 0, 1:] * 256 - w[:, 1 << np.arange(8)] @ c)) < 1e-12
        tv = np.sum(abs(joint[:, 1, 0] - joint[:, 2, 0])) / 2
        ev = eg = ef = 0.0
        for j, p in enumerate(points):
            v = dense(prep[i], p)
            pr = abs(v[0]) ** 2
            dp = 2 * (v[0].conj() * v[1:]).real.T
            ev = max(ev, np.max(abs(joint[:, j, 0] - pr)))
            eg = max(eg, np.max(abs(joint[:, j, 1:] - dp)))
            ef = max(
                ef,
                np.max(abs(study.cfi(joint[:, j, 0], joint[:, j, 1:]) - study.qfi(v))),
            )
        assert ev < 1e-12 and eg < 1e-12 and ef < 1e-10, (ev, eg, ef)
        out.writerow(
            [i, " ".join(map(str, prep[i])), np.linalg.matrix_rank(c), tv, ev, eg, ef]
        )
    assert np.max(abs(sum(c.T @ c for c, _, _ in rows) / 2 - np.eye(16))) < 1e-12


def probabilities(wires, pts, rate):
    # Batched pure states on the independent 8-wire model. Include
    # classical noise by convolving over each disjoint pair of bits.
    indices = np.arange(256)
    v = np.zeros((len(pts), 256), complex)
    v[:, 0] = 1
    for j, neighbor, slot, scale in reduced(wires):
        part = v[:, indices ^ (1 << j)]
        if 0 <= neighbor < 8:
            part *= 1 - 2 * ((indices >> neighbor) & 1)
        theta = pts[:, slot, None] * scale / 2
        v = np.cos(theta) * v - 1j * np.sin(theta) * part
    for j in range(8):
        high = ((indices >> j) & 1) == 1
        v[:, high] *= -1j
        v = (v * (1 - 2 * high) + v[:, indices ^ (1 << j)]) / np.sqrt(2)
    p = abs(v) ** 2
    for i in range(3):
        assert np.max(abs(p[i] - abs(dense(wires, pts[i])[0]) ** 2)) < 1e-12
    flip = 2 * rate * (1 - rate)
    for j in range(8):
        p = (1 - flip) * p + flip * p[:, indices ^ (1 << j)]
    return p


def blind():
    prog = ladder()
    prep = schedule(prog, 16)[3]
    coeff = [s[0] for s in get(prog, prep, [np.zeros(16)])]
    w = study.walsh([1 << i for i in range(8)], 8)
    rng = np.random.default_rng(27619)
    trials = 512
    t = np.tile(w, (2, 1))
    rng.shuffle(t)
    theta = t * rng.uniform(0.03, 0.09, t.shape)
    u = np.tile(w, (2, 1))
    rng.shuffle(u)
    out.writerow(
        "scenario shots trials readout_flip settings target_correct target_all target_rmse nuisance_correct nuisance_rmse all_16_correct".split()
    )
    for label, phi in [
        ("clean", np.zeros_like(theta)),
        ("independent", u * rng.uniform(0.03, 0.09, t.shape)),
        ("opposed", -1.5 * theta),
    ]:
        for rate in (0.0, 0.01):
            ps = [probabilities(wires, np.c_[theta, phi], rate) for wires in prep]
            for shots in (1024, 4096, 16384):
                # Share the first half of the baseline sample with the
                # two-setting design. Both receive the same total shots.
                counts = [
                    np.array([rng.multinomial(shots // 2, p) for p in ps[k]])
                    for k in (0, 0, 1)
                ]
                for k in (0, 1):
                    est = (
                        counts[0] @ (w @ coeff[0]) + counts[1 + k] @ (w @ coeff[k])
                    ) / shots
                    success = np.sign(est[:, :8]) == np.sign(theta)
                    both = np.sign(est[:, 8:]) == np.sign(phi)
                    has_nuisance = k and label != "clean"
                    out.writerow(
                        [
                            label,
                            shots,
                            trials,
                            rate,
                            k + 1,
                            int(success.sum()),
                            int(success.all(1).sum()),
                            np.sqrt(np.mean((est[:, :8] - theta) ** 2)),
                            int(both.sum()) if has_nuisance else "",
                            np.sqrt(np.mean((est[:, 8:] - phi) ** 2)) if k else "",
                            int((success & both).all(1).sum()) if has_nuisance else "",
                        ]
                    )


def patterns():
    # Multiple parities and several labels per parity. Compare to an
    # independent exhaustive subspace search on five marker wires.
    rng = np.random.default_rng(28217)
    for sets in (1, 3, 8):
        for size in (2, 3, 4, 5, 8):
            for rep in range(8):
                yield (
                    sets,
                    size,
                    rep,
                    [
                        list(map(int, rng.choice(32, size, replace=False)))
                        for _ in range(sets)
                    ],
                )


def subspaces():
    current = {frozenset([0])}
    while current:
        yield from current
        current = {
            v | frozenset(j ^ i for j in v)
            for v in current
            for i in range(32)
            if i not in v
        }


def general():
    spaces = list(subspaces())
    assert len(spaces) == 374
    # A subspace fails if any forbidden difference is orthogonal to it.
    forbidden = [
        {i for i in range(1, 32) if all((v & i).bit_count() % 2 == 0 for v in s)}
        for s in spaces
    ]
    out.writerow(
        "groups size trial labels settings optimal_settings fisher_error build_us".split()
    )
    for sets, size, rep, rows in patterns():
        lines = [str(sets + 5), "Z0"]
        diff = set()
        for j, row in enumerate(rows):
            diff.update(a ^ b for a in row for b in row if a != b)
            for k, mask in enumerate(row):
                lines.append(
                    f"R {j * size + k} 1 X{j}"
                    + "".join(f" Z{sets + i}" for i in range(5) if mask >> i & 1)
                )
        optimum = next(
            len(s) for s, f in zip(spaces, forbidden, strict=True) if not f & diff
        )
        ns, labels, group, prep = schedule("\n".join(lines), sets * size)
        assert labels == sets * size and group == size and len(prep) >= optimum
        signs = np.array([sum(1 << (j - sets) for j in wires) for wires in prep])
        assert len(set(signs)) == len(prep)
        error = 0
        for row in rows:
            a = study.walsh(row, 5)[signs]
            error = max(error, np.max(abs(a.T @ a / len(prep) - np.eye(size))))
        assert not error
        out.writerow([sets, size, rep, labels, len(prep), optimum, error, ns / 1e3])


def spectator():
    # Each upper pulse has a coherent coupling to a spectator via Z.
    # If the spectator is kept in |0>, the coupling folds exactly
    # into the corresponding top angle, for any offsets and settings.
    prog = ladder()
    lines = ["19"]
    for line in prog.splitlines()[1:]:
        lines.append(line)
        if line.startswith("R "):
            _, slot, *args = line.split()
            if int(slot) < 8:
                lines.append(f"R {int(slot) + 16} " + " ".join(args) + " Z18")
    expanded = "\n".join(lines)
    base = "19" + prog[2:]
    rng = np.random.default_rng(28307)
    vals = rng.choice([-1, 1], size=(512, 24)) * rng.uniform(0.03, 0.09, (512, 24))
    w = study.walsh([1 << i for i in range(8)], 8)
    out.writerow(
        "model parameters settings fisher_rank rate shots trials top_all top_rmse bottom_rmse spectator_rmse all_24".split()
    )
    for model, p, npar in [("omitted", base, 16), ("included", expanded, 24)]:
        prep = schedule(p, npar)[3]
        assert len(prep) == (2 if npar == 16 else 4)
        rows = []
        for wires in prep:
            c = study.compile_plan(prepare(p, wires), npar)[4]
            truth = study.compile_plan(prepare(expanded, wires), 24)[4]
            assert np.array_equal(
                truth[:, 16:], (-1 if 18 in wires else 1) * truth[:, :8]
            )
            if npar == 16:
                assert 18 not in wires
            points = vals[:, :16].copy()
            points[:, :8] += (-1 if 18 in wires else 1) * vals[:, 16:]
            rows.append((wires, c, truth, points))
        gram = sum(c.T @ c for _, _, c, _ in rows) / len(rows)
        rank = np.linalg.matrix_rank(gram)
        assert rank == npar
        if npar == 24:
            assert np.max(abs(gram - np.eye(24))) < 1e-12
        for rate in (0.0, 0.01):
            ps = [probabilities(wires, points, rate) for wires, _, _, points in rows]
            for shots in (1024, 4096, 16384):
                est = np.zeros((512, npar))
                for (_, c, _, _), pr in zip(rows, ps, strict=True):
                    sets = np.array(
                        [rng.multinomial(shots // len(rows), q) for q in pr]
                    )
                    est += sets @ (w @ c) / shots
                good = np.sign(est) == np.sign(vals[:, :npar])
                rms = np.sqrt(
                    np.mean(
                        (est - vals[:, :npar]).reshape(512, -1, 8) ** 2, axis=(0, 2)
                    )
                )
                out.writerow(
                    [
                        model,
                        npar,
                        len(rows),
                        rank,
                        rate,
                        shots,
                        512,
                        int(good[:, :8].all(1).sum()),
                        *rms,
                        *(["", ""] if npar == 16 else [int(good.all(1).sum())]),
                    ]
                )


if __name__ == "__main__":
    study.exe = sys.argv[1]
    out = csv.writer(sys.stdout, lineterminator="\n")
    with tempfile.TemporaryDirectory() as tmp:
        study.tmp = Path(tmp)
        {"check": check, "blind": blind, "general": general, "spectator": spectator}[
            sys.argv[2]
        ]()
