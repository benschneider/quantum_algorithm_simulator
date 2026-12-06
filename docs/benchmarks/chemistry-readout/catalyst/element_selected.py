"""Test observable-domain contraction beyond the product table allowance."""

import ctypes as ct
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter as clock

import numpy as np
import element_series as e
from element_batch import evaluator


def wide(n):
    # Vacuum, one excitation, or an adjacent pair on a ring.
    addr = (
        [0]
        + [1 << i for i in range(n)]
        + [(1 << i) | (1 << ((i + 1) % n)) for i in range(n)]
    )
    gates = [(1 << i, 1 << i, i) for i in range(n)] + [
        (i, (i + 1) % n, 2**64 - 1) for i in range(n)
    ]
    rng = np.random.default_rng(330 + n)
    ps = rng.normal(0, 1 / np.sqrt(n), (32, n))
    ps[0] = 0
    ps[1, -1] = np.pi
    ps[2, -2:] = np.pi
    ps[3] = np.pi / 2
    h = rng.normal(size=(len(addr), len(addr)))
    h = (h + h.T) / np.sqrt(2 * len(addr))
    return (
        (n, np.array(gates, dtype="u8"), np.array(addr, dtype="u8"), np.eye(n)),
        ps,
        h,
    )


def shift(n, model=None):
    enc, ps, h = wide(n) if model is None else model
    occ = (enc[2][:, None] >> np.arange(n, dtype="u8")) & 1
    sign = (-1.0) ** np.sum(occ * np.roll(occ, 1, axis=1), axis=1)
    shifts = np.eye(n) * np.pi / 2
    rows = []
    for p in ps:
        q = np.vstack([p, p + shifts, p - shifts])[:, None, :] / 2
        a = np.prod(np.where(occ, np.sin(q), np.cos(q)), axis=2) * sign
        vals = np.sum((a @ h) * a, axis=1)
        rows.append(np.r_[vals[0], (vals[1 : n + 1] - vals[n + 1 :]) / 2])
    return np.array(rows)


def worker(folder, case, mode):
    if case.startswith("W"):
        enc, ps, _ = wide(int(case[1:]))
        key = case
    else:
        enc, ps, *_ = e.setup("23", int(case[2:]), "double")
        key = "23"
    cap = 1 << 20 if mode == "default" else 1 << 21
    if mode == "previous":
        e.old.lib = lambda _: ct.CDLL(str(folder / "batch-worker"))
        cap = None
    t = clock()
    try:
        a = e.Auto(folder, key, "auto", encoded=enc, cap=cap)
    except ValueError as ex:
        if str(ex) != "plan declined" or mode != "previous":
            raise
        print("null")
        return
    setup = (clock() - t) * 1e3
    selected = a.dll.weighted_selected
    selected.restype = ct.c_bool
    selected.argtypes = [ct.c_void_p]
    assert selected(a.handle) == (mode == "default")

    def time(tile):
        call = evaluator(a, ps, tile)
        outputs = call().tolist()
        t = clock()
        for _ in range(12):
            call()
        return outputs, (clock() - t) * 1e6 / (12 * len(ps)), e.old.rss()

    outputs, us, rss = time(1)
    batch, bt, brss = time(32)
    print(
        json.dumps(
            [
                dict(
                    case=case,
                    mode=mode,
                    cap=cap,
                    addresses=len(enc[2]),
                    coefficients=int(a.info[0]),
                    setup_ms=setup,
                    us_per_frame=us,
                    batch_us=bt,
                    rss_MiB=rss,
                    batch_rss_MiB=brss,
                ),
                outputs,
                batch,
            ]
        )
    )
    a.close()


def bench(folder, work):
    for file in ["worker", "23.npy", "23-core.npy", "23-audit.npz", "batch-worker"]:
        if (folder / file).exists():
            (work / file).symlink_to((folder / file).resolve())
    refs = {}
    apply = e.operator(work, "23")
    for count in (4, 112):
        refs[f"Mn{count}"] = e.reference("23", count, apply, "double")[0]
    for n in (16, 32, 64):
        _, _, h = wide(n)
        np.save(work / f"W{n}.npy", h)
        np.save(work / f"W{n}-core.npy", 0.0)
        refs[f"W{n}"] = shift(n)
    times = []
    summary = []
    for case, ref in refs.items():

        def call(mode):
            return json.loads(
                subprocess.check_output(
                    [sys.executable, __file__, str(work), case, mode]
                )
            )

        if (work / "batch-worker").exists():
            assert call("previous") is None
        modes = ["default", "larger"] if case.startswith("Mn") else ["default"]
        for rep in range(5):
            for mode in modes[:: (-1) ** rep]:
                r, y, batch = call(mode)
                assert ref.shape == np.shape(y) == np.shape(batch)
                err = np.maximum(abs(ref - y), abs(ref - batch))
                assert err.max() < 1e-10
                times.append(
                    dict(
                        **r,
                        rep=rep,
                        energies=len(y),
                        gradients=err[:, 1:].size,
                        max_energy_error=err[:, 0].max(),
                        max_gradient_error=err[:, 1:].max(),
                    )
                )
        for mode in modes:
            rs = [r for r in times if r["case"] == case and r["mode"] == mode]
            row = dict(rs[0])
            del row["rep"]
            for k in [
                "setup_ms",
                "us_per_frame",
                "rss_MiB",
                "batch_us",
                "batch_rss_MiB",
            ]:
                row[k] = np.median([r[k] for r in rs])
            for k in ["max_energy_error", "max_gradient_error"]:
                row[k] = max(r[k] for r in rs)
            summary.append(row)
    e.old.save(e.old.HERE / "element_selected.csv", summary)
    e.old.save(e.old.HERE / "element_selected_times.csv", times)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if len(sys.argv) == 2:
        with tempfile.TemporaryDirectory() as t:
            bench(folder, Path(t))
    else:
        worker(folder, *sys.argv[2:])
