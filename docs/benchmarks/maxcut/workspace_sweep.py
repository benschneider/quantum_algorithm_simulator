"""Benchmark the index map and workspace independently on paired angle vectors."""

import csv
import hashlib
import os
from collections import Counter
from pathlib import Path
import subprocess
import sys
import tempfile
from network_sweep import HERE, cones, graph, np, points, run
from planner_sweep import native

CASES = [(4096, 2, 311), (4096, 3, 311), (4096, 4, 311), (128, 4, 311), (128, 4, 809)]
MODES = [
    ("original", "fresh"),
    ("original", "shared"),
    ("packed", "fresh"),
    ("packed", "shared"),
]


def refs(n, p, seed, keys):
    result = []
    for b in range(2):
        path = HERE / "depth-four" / "references" / f"{n}-{p}-{seed}-{b}.csv"
        if not path.exists():
            path = HERE / "workspace" / path.name
        if not path.exists():
            path = HERE / "planning" / path.name
        if not path.exists():
            assert p < 4
            return None
        a = np.loadtxt(path, delimiter=",", skiprows=1)
        assert np.array_equal(
            a[:, :3], [(i, c, k[0]) for i, (k, c) in enumerate(keys.items())]
        )
        local = a[:, 3:]
        result.append((local, np.array(list(keys.values())) @ local))
    return result


def digest(*arrays):
    return hashlib.sha256(
        b"".join(a.astype("<f8").tobytes() for a in arrays)
    ).hexdigest()


def trials(tmp, workers, products=False, cases=CASES):
    modes = [(name, "shared") for name in workers] if products else MODES
    label = "kernel" if products else "map"
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        f"n depth seed {label} buffers trial first_binding classes scope arena_bytes extract_ms compile_ms first_ms next_ms wall_ms worker_MiB local_max_delta total_cut_delta total_grad_delta sha256".split()
    )
    for n, p, seed in cases:
        edges = graph(n, True, seed)
        keys = Counter(cones(n, edges, p))
        ref = refs(n, p, seed, keys)
        pts = points(p)[:2]
        expected = {}
        for trial in range(-1, 3):
            # Reverse the bindings once to check every local output at both.
            b = int(trial < 0)
            order = modes[trial:] + modes[:trial]
            if trial == 1 and not products:
                order = order[::-1]
            for method, mode in order:
                os.environ["PARITY_BUFFERS"] = mode
                local, vals, s = native(
                    workers[method],
                    tmp,
                    n,
                    edges,
                    pts[::-1] if b else pts,
                    len(keys),
                    "refine",
                )
                assert local.shape == (len(keys), 2 * p + 1) and vals.shape == (
                    2,
                    2 * p + 1,
                )
                assert np.isfinite(local).all() and np.isfinite(vals).all()
                token = digest(local, vals)
                assert expected.setdefault(b, token) == token
                errs = [""] * 3
                if ref:
                    errors = np.abs(vals - np.array([ref[b][1], ref[1 - b][1]]))
                    errs = [
                        np.max(np.abs(local - ref[b][0])),
                        errors[:, 0].max(),
                        errors[:, 1:].max(),
                    ]
                    assert errs[0] < 2e-12 and max(errs[1:]) < 2e-9
                out.writerow([n, p, seed, method, mode, trial, b, *s, *errs, token])
                sys.stdout.flush()


def allocation(tmp, workers):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n depth seed map buffers stage live_bytes stage_peak_bytes requests requested_bytes requests_ge_MiB peak_rss_bytes".split()
    )
    for n, p, seed in CASES[2:]:
        edges = graph(n, True, seed)
        (tmp / "edges").write_text(
            str(n) + "\n" + "\n".join(f"{a} {b}" for a, b in edges)
        )
        (tmp / "points").write_text(
            "\n".join(" ".join(map(str, x)) for x in points(p)[:2])
        )
        for method, mode in MODES:
            proc = subprocess.run(
                [workers[method], tmp / "edges", tmp / "points", "refine"],
                env=dict(os.environ, PARITY_BUFFERS=mode),
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
                check=True,
            )
            rows = list(csv.reader(proc.stderr.splitlines()))
            stages = [
                "extract",
                "compile",
                "buffers",
                "evaluate",
                "buffers",
                "evaluate",
            ]
            assert [r[0] for r in rows] == stages
            for i, row in enumerate(rows):
                if i >= 2:
                    row[0] += str(1 + (i >= 4))
                out.writerow([n, p, seed, method, mode, *row])
            sys.stdout.flush()


def previous(tmp, worker):
    for n, p, seed in CASES:
        edges = graph(n, True, seed)
        count = len(Counter(cones(n, edges, p)))
        pts = points(p)[:2]
        for b in (0, 1):
            local, vals, _ = native(
                worker, tmp, n, edges, pts[::-1] if b else pts, count, "refine"
            )
            print(n, p, seed, b, digest(local, vals))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "products":
        with tempfile.TemporaryDirectory() as raw:
            trials(
                Path(raw),
                dict(zip(("before", "after"), map(Path, sys.argv[2:]), strict=True)),
                True,
            )
    elif mode == "digests":
        with tempfile.TemporaryDirectory() as raw:
            previous(Path(raw), Path(sys.argv[2]))
    elif mode in ("build", "meter"):
        d = Path(sys.argv[2])
        d.mkdir(exist_ok=True, parents=True)
        flags = (
            {"extra_crates": ("libc",), "rustc_args": ["--cfg", "profile"]}
            if mode == "meter"
            else {}
        )
        run.build(d, HERE / "network_worker.rs", **flags)
    else:
        workers = dict(
            zip(["original", "packed"], map(Path, sys.argv[2:]), strict=True)
        )
        with tempfile.TemporaryDirectory() as raw:
            {"trials": trials, "allocation": allocation}[mode](Path(raw), workers)
