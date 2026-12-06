"""Per-term audit of the full CZ circuit against local conjugation and explicit derivatives."""

from pathlib import Path
import sys
import numpy as np
from manganese_auto import Auto, old, encode
from manganese_plan_check import prepare, check


def terms(folder):
    full = Auto(folder, 6, "global")
    words = np.arange(16, dtype="u4")
    dll = full.dll
    h = dll.plans_new(3, 16, words)
    assert h
    mix = old.control(3)[1]

    def local(params):
        out = np.empty((16, 4))
        assert dll.plans_eval(h, mix @ params, out)
        return np.column_stack([out[:, 0], out[:, 1:] @ mix])

    def word(x, z):
        return sum(
            [[0, 3], [1, 2]][(x >> i) & 1][(z >> i) & 1] << (2 * i) for i in range(2)
        )

    pairs = []
    for x, z in full.obs:
        x, z = map(int, (x, z))
        # CZ on 0,2 maps X0 to X0 Z2 and X2 to Z0 X2.
        new = z ^ ((x & 1) << 2) ^ ((x & 4) >> 2)
        phase = (((x & z).bit_count() - (x & new).bit_count()) // 2) + int(x & 5 == 5)
        pairs.append((word(x, new), word(x >> 2, new >> 2), (-1.0) ** phase))
    err = np.zeros((len(pairs), 4))
    for params in old.frames(6):
        raw = full.terms(params)
        whole = np.column_stack([raw[:, 0], raw[:, 1:] @ full.mix])
        a, b = local(params[:2]), local(params[2:])
        manual = np.array(
            [sg * np.r_[a[i] * b[j, 0], b[j, 1:] * a[i, 0]] for i, j, sg in pairs]
        )
        vals, der = prepare((3, 3), params)
        px = full.mats[:, full.addr[:, None], full.addr] @ vals
        direct = np.column_stack([px @ vals, 2 * px @ der.T])
        for j, v in enumerate([manual, direct]):
            err[:, 2 * j] = np.maximum(err[:, 2 * j], abs(whole[:, 0] - v[:, 0]))
            err[:, 2 * j + 1] = np.maximum(
                err[:, 2 * j + 1], np.max(abs(whole[:, 1:] - v[:, 1:]), axis=1)
            )
    assert err.max() < 1e-12
    old.save(
        old.HERE / "manganese_auto_terms.csv",
        [
            dict(
                x=x,
                z=z,
                coefficient=c,
                manual_value=e[0],
                manual_gradient=e[1],
                direct_value=e[2],
                direct_gradient=e[3],
            )
            for (x, z), c, e in zip(full.obs, full.coef, err)
        ],
    )
    print("terms", len(err), err.max(axis=0))
    dll.plans_free(h)
    full.close()


def adjustable(folder):
    # Append an adjustable Y0 Z2 after the fixed CZ. Compare all five
    # derivatives with an explicit real rotation in the full padded register.
    dims = (3, 3)
    auto = Auto(folder, 6, "auto")
    n, gates, addr, mix = encode(dims)
    p = len(mix)
    gates = np.vstack([gates, np.array([[1, 5, p]], dtype="u8")])
    info = np.zeros(n + 2, dtype="u8")
    m = np.load(folder / "6.npy")
    handle = auto.dll.weighted_new(
        n, p + 1, len(gates), gates, len(addr), addr, m, info
    )
    assert handle and info[2] == 15 and not info[3:].any()
    gen = np.zeros((16, 16))
    for i in range(16):
        gen[i ^ 1, i] = (-1) ** (i & 5).bit_count()
    worst = 0
    for t, params in zip(np.linspace(0, 2, 32), old.frames(6)):
        rot = np.cos(t / 2) * np.eye(16) + np.sin(t / 2) * gen
        vals, der = prepare(dims, params)
        v = rot[:, addr] @ vals
        dv = np.column_stack([rot[:, addr] @ der.T, gen @ v * 0.5])
        hv = m @ v[addr]
        expect = np.r_[v[addr] @ hv, 2 * hv @ dv[addr]]
        out = np.empty(p + 2)
        assert auto.dll.weighted_eval(handle, p + 1, np.r_[mix @ params, t], out)
        actual = np.r_[out[0], out[1:-1] @ mix, out[-1]]
        worst = max(worst, np.max(abs(expect - actual)))
    assert worst < 1e-12
    print("adjustable error", worst)
    auto.dll.weighted_free(handle)
    auto.close()


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    terms(folder)
    adjustable(folder)
    for k in (6, 23):
        a = Auto(folder, k, "auto")
        print(k, a.info)
        assert list(a.info[2:][a.info[2:] != 0]) == (
            [3, 12] if k == 6 else [7, 56, 448, 3584]
        )
        if k == 23:
            # Insert an adjustable bridge before the CZ suffix. Two
            # three-wire factors now form a six-wire component.
            n, gates, addr, mix = encode(old.DIMS[k])
            pos = np.flatnonzero(gates[:, 2] == 2**64 - 1)[0]
            gates = np.vstack(
                [gates[:pos], np.array([[1, 9, len(mix)]], dtype="u8"), gates[pos:]]
            )
            h = a.dll.weighted_new(
                n,
                len(mix) + 1,
                len(gates),
                gates,
                len(addr),
                addr,
                np.load(folder / "23.npy"),
                np.empty(n + 2, dtype="u8"),
            )
            assert h
            a.dll.weighted_free(h)
        a.close()
    check(folder, auto=True)
