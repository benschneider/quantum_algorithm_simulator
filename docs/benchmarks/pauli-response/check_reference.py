"""Validate the spatial trace against full evolution of serialized echoes."""

import os

from echo import POINTS, fixture, np, reference


def state(program, point):
    lines = program.splitlines()
    idx = np.arange(1 << int(lines[0]))
    # State plus one tangent state for each slot.
    v = np.zeros((len(point) + 1, len(idx)), complex)
    v[0, 0] = 1.0
    assert lines[1] == "Z0"
    for line in lines[2:]:
        op, num, *rest = line.split()
        i = int(num)
        mask = 1 << i
        sign = 1 - 2 * ((idx >> i) & 1)
        if op == "H":
            v = (sign * v + v[:, idx ^ mask]) / np.sqrt(2)
        elif op in ("S", "D"):
            v[:, sign == -1] *= 1j if op == "S" else -1j
        elif op == "C":
            v = v[:, idx ^ (((idx >> i) & 1) << int(rest[0]))]
        else:
            assert op == "R"
            k = float(rest[0]) / 2
            c, s = np.cos(k * point[i]), np.sin(k * point[i])
            w = v.copy()
            for token in rest[1:]:
                j = int(token[1:])
                if token[0] in "XY":
                    w = w[:, idx ^ (1 << j)]
                if token[0] in "YZ":
                    w = w * (1 - 2 * ((idx >> j) & 1))
                if token[0] == "Y":
                    w *= -1j
            u = c * v - 1j * s * w
            u[i + 1] += k * (-s * v[0] - 1j * c * w[0])
            v = u
    return v


def dense(program, point):
    v = state(program, point)
    idx = np.arange(v.shape[1])
    r = (v.conj() * ((1 - 2 * (idx & 1)) * v[0])).sum(axis=1).real
    r[1:] *= 2
    return r


if __name__ == "__main__":
    worst = 0
    for shuffle in ("", "1"):
        os.environ["SHUFFLE"] = shuffle
        for seed in (311, 809, 1259):
            # Largest chain supported by the witness, up to four edges.
            for m in range(4, 0, -1):
                try:
                    program, model, _ = fixture(12, m, m, seed)
                    break
                except ValueError:
                    if m == 1:
                        raise
            for p in POINTS:
                err = np.max(np.abs(dense(program, p) - reference(model, p)))
                assert err < 5e-12
                worst = max(worst, err)
    print("12 wires, 18 bindings, worst absolute error", worst)
