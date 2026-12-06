"""Independent gate amplitudes and derivatives, original matrix-free orbital operator."""

import sys
from pathlib import Path
import csv
from pyscf import fci, lib
import numpy as np
from manganese_plan import DIMS, HERE, frames, save


def prepare(dims, angles):
    # Enumerate the paths leading to each allowed output. Differentiate
    # their products explicitly, including at zeros where division is unsafe.
    coordinates = np.indices(dims).reshape(len(dims), -1)
    x = np.ones(coordinates.shape[1])
    derivative = np.zeros((len(angles), len(x)))
    j = 0
    for d, v in zip(dims, coordinates):
        width = 2 ** (d - 1).bit_length()
        while width > 1:
            for start in range(0, d, width):
                mid = start + width // 2
                if mid >= d:
                    continue
                left = (v >= start) & (v < mid)
                right = (v >= mid) & (v < start + width)
                a = angles[j] * 0.5
                c, s = np.cos(a), np.sin(a)
                mult = np.where(left, c, np.where(right, s, 1))
                derivative *= mult
                derivative[j] = 0.5 * x * np.where(left, -s, np.where(right, c, 0))
                x *= mult
                j += 1
            width //= 2
    assert j == len(angles)
    for a, b in zip(coordinates[:-1], coordinates[1:]):
        idx = ((a & b) & 1) != 0
        x[idx] *= -1
        derivative[:, idx] *= -1
    assert abs(x @ x - 1) < 1e-13 and np.max(abs(derivative @ x)) < 1e-13
    return x, derivative


def check(folder, auto=False):
    prefix = "manganese_auto" if auto else "manganese_plan"
    outputs = np.load(folder / ("auto_outputs.npz" if auto else "outputs.npz"))
    rows = []
    summary = []
    with (HERE / f"{prefix}_times.csv").open() as f:
        times = list(csv.DictReader(f))
    for k in (6, 23):
        modes = ["pauli", "direct", "dense", "factored"]
        if auto:
            modes += ["auto"] + (["global"] if k == 6 else [])
        z = np.load(folder / f"{k}-audit.npz")
        addr, t, op = z["addr"], z["t"], z["op"]
        ne = tuple(map(int, z["ne"]))
        core = float(np.load(folder / f"{k}-core.npy"))
        expected = []
        for i, angles in enumerate(frames(k)):
            x, dx = prepare(DIMS[k], angles)
            if i >= 4:
                assert np.all(x != 0)
            v = np.zeros(int(z["total"]))
            v[addr] = t @ x if t.size else x
            hv = np.asarray(fci.direct_spin1.contract_2e(op, v, k, ne)).ravel()[addr]
            if t.size:
                hv = t.T @ hv
            hv -= float(z["off"]) * x
            expected.append(np.r_[x @ hv, 2 * (dx @ hv)])
            for j, value in enumerate(expected[-1]):
                offset = core if j == 0 else 0
                rows.append(
                    dict(
                        k=k,
                        frame=i,
                        component="energy" if j == 0 else str(j - 1),
                        angle_rad="" if j == 0 else angles[j - 1],
                        reference=offset + value,
                        **{m: offset + outputs[f"{k}-{m}"][i, j] for m in modes},
                    )
                )
        for mode in modes:
            out = outputs[f"{k}-{mode}"]
            delta = abs(out - expected)
            e = abs((out[:, 0] + core) - (np.array(expected)[:, 0] + core))
            assert delta.max() < 1e-9 and e.max() < 1e-9
            rs = [r for r in times if int(r["k"]) == k and r["mode"] == mode]
            assert len(rs) == 2 * len(modes)
            med = {
                key: np.median([float(r[key]) for r in rs])
                for key in ["setup_ms", "first_us", "warm_us", "peak_MiB"]
            }
            pair = abs(out - outputs[f"{k}-pauli"])
            summary.append(
                dict(
                    k=k,
                    mode=mode,
                    **med,
                    max_energy_error=e.max(),
                    max_gradient_error=delta[:, 1:].max(),
                    vs_pauli_centered_energy=pair[:, 0].max(),
                    vs_pauli_gradient=pair[:, 1:].max(),
                )
            )
    save(HERE / f"{prefix}_values.csv", rows)
    save(HERE / f"{prefix}_summary.csv", summary)


if __name__ == "__main__":
    lib.num_threads(1)
    check(Path(sys.argv[1]))
