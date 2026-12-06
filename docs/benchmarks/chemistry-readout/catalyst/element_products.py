"""Compare shared intermediate products with independent products by address."""

import ctypes as ct
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter as clock

import numpy as np
from element_lanes import e, wide, shift, measure

CASES = ["W16", "W32", "W64", "Perm64", "Even64", "Random64", "MnBase", "Mn112"]


def model(case):
    n = int(case[-2:])
    enc, ps, h = wide(n)
    _, gs, addr, mix = enc
    if case in ("Perm64", "Even64"):
        perm = np.random.default_rng(481).permutation(n).tolist()

        if case == "Even64":
            perm = [i // 2 + (i % 2) * (n // 2) for i in range(n)]

        def idx(a):
            return sum(((int(a) >> i) & 1) << j for i, j in enumerate(perm))

        for g in gs:
            if g[2] == 2**64 - 1:
                g[:2] = [perm[int(w)] for w in g[:2]]
            else:
                g[:2] = [idx(int(x)) for x in g[:2]]
        addr = np.array([idx(a) for a in addr], dtype="u8")
    if case == "Random64":
        rng = np.random.default_rng(733)
        addr = rng.integers(0, 2**64, len(addr), dtype="u8")
        assert len(np.unique(addr)) == len(addr)
        bits = (addr[: len(ps), None] >> np.arange(n, dtype="u8")) & 1
        ps = bits * np.pi + rng.normal(0, 1 / np.sqrt(n), ps.shape)
    return (n, gs, addr, mix), ps, h


def product_count(n, addresses):
    assert n & (n - 1) == 0
    size = 2
    total = len(addresses)
    while size < n:
        for start in range(0, n, size):
            total += len({(int(a) >> start) % (1 << size) for a in addresses})
        size *= 2
    return total


def occupancy():
    # Each k-bit pattern is absent with probability (1 - 2^-k)^d.
    # The d root nodes are stored individually.
    import math

    n, d = 64, 129
    expected = d + sum(
        n / k * 2**k * (-math.expm1(d * math.log1p(-(2.0 ** (-k)))))
        for k in (2, 4, 8, 16, 32)
    )
    rows = []
    for seed in range(256):
        a = np.random.default_rng(seed).integers(0, 2**64, d, dtype="u8")
        rows.append(dict(seed=seed, expected=expected, products=product_count(n, a)))
    e.old.save(e.old.HERE / "element_products_occupancy.csv", rows)
    x = np.array([r["products"] for r in rows])
    print(expected, x.mean(), x.std(ddof=1), x.min(), x.max())


def worker(folder, case, mode, rep):
    cap = 1 << 20
    if case == "Mn112":
        enc, ps, *_ = e.setup("23", 112, "double")
        key = "23"
    elif case == "MnBase":
        enc = e.encode(e.MODELS["23"][0])
        ps = e.old.frames(23)
        key = "23"
        cap = 400000
    else:
        enc, ps, _ = model(case)
        key = case
    t = clock()
    a = e.Auto(folder, key, "auto", encoded=enc, cap=cap)
    setup = (clock() - t) * 1e3
    count = 0
    if mode == "current":
        f = a.dll.weighted_products
        f.argtypes = [ct.c_void_p]
        f.restype = ct.c_size_t
        count = f(a.handle)
        if not case.startswith("Mn"):
            n, _, addresses, _ = enc
            # Independent prediction from projected address counts.
            predicted = product_count(n, addresses)
            assert predicted == count
        if case == "Even64":
            assert count == 511
    g = int(np.count_nonzero(a.info[2:]))
    d = len(enc[2])
    rows = measure(a, ps, case, mode, [1, 32], rep)
    for r, _ in rows:
        r.update(
            d=d,
            groups=g,
            unshared_products=(g - 1) * d,
            shared_products=count,
            setup_ms=setup,
        )
    print(json.dumps(rows))
    a.close()


def bench(path, w):
    from manganese_plan_check import prepare

    for name in ["23.npy", "23-core.npy", "23-audit.npz", "worker"]:
        (w / name).symlink_to((path / name).resolve())
    old = w / "old"
    old.mkdir()
    modes = ["current"]
    if (path / "lanes-worker").exists():
        (old / "worker").symlink_to((path / "lanes-worker").resolve())
        modes.append("old")
    op = e.operator(w, "23")
    refs = {}
    for case in CASES:
        if case == "Mn112":
            refs[case] = e.reference("23", 112, op, "double")[0]
        elif case == "MnBase":
            result = []
            for params in e.old.frames(23):
                v, j = prepare(e.MODELS["23"][0], params)
                hv = op(v)
                result.append(np.r_[v @ hv, 2 * j @ hv])
            refs[case] = np.array(result)
        else:
            m = model(case)
            np.save(w / f"{case}.npy", m[2])
            np.save(w / f"{case}-core.npy", 0.0)
            refs[case] = shift(
                int(case[-2:]), None if case in ("Perm64", "Even64") else m
            )
    for name in w.glob("*.npy"):
        (old / name.name).symlink_to(name)
    times = []
    ys = {}
    for rep in range(5):
        for case, ref in refs.items():
            for mode in modes[:: (-1) ** rep]:
                folder = old if mode == "old" else w
                for row, y in json.loads(
                    subprocess.check_output(
                        [sys.executable, __file__, str(folder), case, mode, str(rep)]
                    )
                ):
                    assert ref.shape == np.shape(y)
                    err = abs(ref - y)
                    assert err.max() < 1e-10
                    assert np.array_equal(ys.setdefault((case, mode), np.array(y)), y)
                    times.append(
                        dict(
                            **row,
                            rep=rep,
                            energies=len(y),
                            gradients=err[:, 1:].size,
                            energy_error=err[:, 0].max(),
                            gradient_error=err[:, 1:].max(),
                        )
                    )
    summary = []
    for case in CASES:
        diff = (
            np.max(abs(ys[case, "current"] - ys[case, "old"]))
            if "old" in modes
            else None
        )
        for mode in modes:
            for width in [1, 32]:
                rs = [
                    r
                    for r in times
                    if r["case"] == case and r["layout"] == mode and r["width"] == width
                ]
                row = dict(rs[0], max_diff_previous=diff)
                del row["rep"]
                for k in ["us_per_frame", "rss_MiB", "setup_ms"]:
                    row[k] = np.median([r[k] for r in rs])
                summary.append(row)
    e.old.save(e.old.HERE / "element_products.csv", summary)
    e.old.save(e.old.HERE / "element_products_times.csv", times)


if __name__ == "__main__":
    if sys.argv[1:] == ["--occupancy"]:
        occupancy()
        sys.exit(0)
    folder = Path(sys.argv[1])
    if len(sys.argv) == 2:
        with tempfile.TemporaryDirectory() as t:
            bench(folder, Path(t))
    else:
        worker(folder, sys.argv[2], sys.argv[3], int(sys.argv[4]))
