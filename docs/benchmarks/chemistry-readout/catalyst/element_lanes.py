"""Sparse contraction across independent trials and matched tensor control."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter as clock
import numpy as np
from element_batch import evaluator
from element_selected import wide, shift, e

CASES = ["Mn4", "Mn112", "W16", "W32", "W64"]
WIDTHS = [1, 2, 4, 8, 16, 32]


def worker(folder, case, layout, widths, rep):
    if case.startswith("Mn"):
        enc, ps, *_ = e.setup("23", int(case[2:]), "double")
        key = "23"
    else:
        enc, ps, _ = wide(int(case[1:]))
        key = case
    cap = 1 << 21 if layout == "tensor" else 1 << 20
    a = e.Auto(folder, key, "auto", encoded=enc, cap=cap)
    print(json.dumps(measure(a, ps, case, layout, widths, rep)))
    a.close()


def measure(a, ps, case, layout, widths, rep):
    coeff = int(a.info[0])
    check = evaluator(a, ps, 1)()
    rows = []
    for width in np.random.default_rng(rep).permutation(widths):
        width = int(width)
        call = evaluator(a, ps, width)
        out = call()
        err = np.max(abs(check - out))
        if layout != "tensor":
            assert np.array_equal(check, out)
        t = clock()
        for _ in range(12):
            call()
        us = (clock() - t) * 1e6 / (12 * len(ps))
        rows.append(
            [
                dict(
                    case=case,
                    layout=layout,
                    width=width,
                    us_per_frame=us,
                    coefficients=coeff,
                    rss_MiB=e.old.rss(),
                    max_single_diff=float(err),
                ),
                out.tolist(),
            ]
        )
    return rows


def bench(folder, work, pilot):
    for name in ["worker", "23.npy", "23-core.npy", "23-audit.npz"]:
        (work / name).symlink_to((folder / name).resolve())
    op = e.operator(work, "23")
    refs = {}
    for n in (4, 112):
        refs[f"Mn{n}"] = e.reference("23", n, op, "double")[0]
    for n in (16, 32, 64):
        _, _, h = wide(n)
        np.save(work / f"W{n}.npy", h)
        np.save(work / f"W{n}-core.npy", 0.0)
        refs[f"W{n}"] = shift(n)
    base = work / "previous"
    base.mkdir()
    if (folder / "selected-worker").exists():
        (base / "worker").symlink_to((folder / "selected-worker").resolve())
        for name in work.glob("*.npy"):
            (base / name.name).symlink_to(name)
    common = {}
    times = []
    for rep in range(3 if pilot else 5):
        for case, ref in refs.items():
            modes = ["selected"]
            if not pilot:
                if case.startswith("Mn"):
                    modes += ["tensor"]
                if (base / "worker").exists():
                    modes += ["previous"]
            for layout in modes[:: (-1) ** rep]:
                path = base if layout == "previous" else work
                sizes = (
                    [WIDTHS]
                    if pilot
                    else [[32], [1], [2, 4, 8, 16]]
                    if layout == "selected"
                    else [[32]]
                )
                for widths in sizes:
                    rs = json.loads(
                        subprocess.check_output(
                            [
                                sys.executable,
                                __file__,
                                str(path),
                                case,
                                layout,
                                json.dumps(widths),
                                str(rep),
                            ]
                        )
                    )
                    for r, y in rs:
                        assert ref.shape == np.shape(y)
                        if layout != "tensor":
                            assert np.array_equal(common.setdefault(case, y), y)
                        err = abs(ref - y)
                        assert err.max() < 1e-10
                        times.append(
                            dict(
                                **r,
                                rep=rep,
                                energies=len(y),
                                gradients=err[:, 1:].size,
                                energy_error=err[:, 0].max(),
                                gradient_error=err[:, 1:].max(),
                            )
                        )
    summary = []
    for case in CASES:
        for layout in ["previous", "selected", "tensor"]:
            for width in WIDTHS:
                rs = [
                    r
                    for r in times
                    if r["case"] == case
                    and r["layout"] == layout
                    and r["width"] == width
                ]
                if not rs:
                    continue
                row = dict(rs[0])
                del row["rep"]
                for k in ["us_per_frame", "rss_MiB"]:
                    row[k] = np.median([r[k] for r in rs])
                for k in ["energy_error", "gradient_error", "max_single_diff"]:
                    row[k] = max(r[k] for r in rs)
                summary.append(row)
    prefix = "element_lanes_pilot" if pilot else "element_lanes"
    e.old.save(e.old.HERE / f"{prefix}.csv", summary)
    e.old.save(e.old.HERE / f"{prefix}_times.csv", times)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if len(sys.argv) < 4:
        with tempfile.TemporaryDirectory() as t:
            bench(folder, Path(t), "--pilot" in sys.argv)
    else:
        worker(
            folder, sys.argv[2], sys.argv[3], json.loads(sys.argv[4]), int(sys.argv[5])
        )
