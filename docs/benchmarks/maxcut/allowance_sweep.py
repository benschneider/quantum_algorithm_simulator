"""Five-layer MaxCut with bounded storage and an explicit work allowance."""

import csv
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from five_sweep import (
    HERE,
    N,
    DEPTH,
    POINTS,
    FIELDS,
    certificate,
    cones,
    encode,
    graph,
    np,
)
from planner_sweep import native

DATA = HERE / "allowance"
SEEDS = (311, 809, 1259)
os.environ["MAXCUT_ORDER"] = "bfs"


def extract(worker, tmp, seed):
    edges = graph(N, True, seed)
    keys = Counter(cones(N, edges, DEPTH))
    (tmp / "edges").write_text(f"{N}\n" + "".join(f"{i} {j}\n" for i, j in edges))
    (tmp / "points").write_text(" ".join(map(str, POINTS[0])))
    cmd = [worker, tmp / "edges", tmp / "points"]
    rows = subprocess.check_output([*cmd, "classes"], text=True).splitlines()
    back = list(map(int, rows[0].split()))
    reps = {}
    totals = Counter()
    for (key, count), j in zip(keys.items(), back, strict=True):
        cert = certificate(key)
        assert reps.setdefault(j, (cert, key))[0] == cert
        totals[j] += count
    assert len(totals) == len(rows) - 1
    assert sum(totals.values()) == 6144
    assert rows[1:] == [f"{totals[j]} {encode(key)}" for j, (_, key) in reps.items()]
    return edges, back, list(reps.values()), list(totals.values()), cmd


def token(cert):
    return hashlib.sha256(repr(cert).encode()).hexdigest()


def existing(worker, tmp):
    from five_sweep import extract as pinned

    reps = [(certificate(key), key) for key in pinned(worker, tmp)[3]]
    refs = [
        np.loadtxt(HERE / f"five/reference-{b}.csv", delimiter=",", skiprows=1)[:, 3:]
        for b in (0, 1)
    ]
    return {token(c): [r[j] for r in refs] for j, (c, _) in enumerate(reps)}


def compute(pair):
    from torch_reference import evaluate

    ident, key = pair
    return ident, [evaluate(key, p) for p in POINTS]


def refs(worker, tmp):
    known = existing(worker, tmp)
    jobs = {}
    for seed in SEEDS[1:]:
        for c, key in extract(worker, tmp, seed)[2]:
            ident = token(c)
            if ident not in known:
                jobs.setdefault(ident, key)
    print(len(jobs), "new representatives", file=sys.stderr)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["certificate", "binding", *FIELDS])
    with ProcessPoolExecutor(max_workers=4) as pool:
        for ident, vals in pool.map(compute, jobs.items()):
            for b, row in enumerate(vals):
                assert np.isfinite(row).all()
                out.writerow([ident, b, *row])
            sys.stdout.flush()


def admission(worker, tmp):
    os.environ["PARITY_PROFILE"] = "1"
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "seed",
            "limit",
            "id",
            "visits",
            "assignments",
            "count",
            "wires",
            "scope",
            "bytes",
        ]
    )
    for seed in SEEDS[1:]:
        *_, cmd = extract(worker, tmp, seed)
        for cap in [1 << i for i in range(24, 29)]:
            os.environ["PARITY_VISITS"] = str(cap)
            rows = [
                list(map(int, line.split()))
                for line in subprocess.check_output(
                    [*cmd, "detail"], text=True
                ).splitlines()
            ]
            if cap == 1 << 24:
                start = rows
            for i, (old, row) in enumerate(zip(start, rows, strict=True)):
                if old[1]:
                    assert old == row
                else:
                    assert row[0] <= cap and row[-1] <= 32 << 20
                    out.writerow([seed, cap, i, *row])
            sys.stdout.flush()


def trials(worker, tmp):
    import math
    from workspace_sweep import digest

    known = existing(worker, tmp)
    with (DATA / "reference.csv").open() as f:
        for row in csv.DictReader(f):
            ident = row["certificate"]
            pair = known.setdefault(ident, [])
            assert int(row["binding"]) == len(pair)
            pair.append(np.array([float(row[k]) for k in FIELDS]))
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "seed cap trial first_binding workers budget_MiB classes scope max_plan_bytes extract_ms compile_ms first_ms next_ms wall_ms peak_MiB batch_bytes lanes local_value_delta local_grad_delta total_value_delta total_grad_delta sha256".split()
        + FIELDS
    )
    with (HERE / "five/trials.csv").open() as f:
        prev = {int(r["first_binding"]): r["sha256"] for r in csv.DictReader(f)}
    for seed in SEEDS:
        edges, back, reps, counts, _ = extract(worker, tmp, seed)
        refs = np.array([known[token(c)] for c, _ in reps])
        total = np.array(
            [
                [math.fsum(x) for x in (refs[:, b, :] * np.array(counts)[:, None]).T]
                for b in (0, 1)
            ]
        )
        assert np.isfinite(refs).all()
        hashes = {}
        cap = 1 << 28 if seed != 809 else 1 << 25
        os.environ["PARITY_VISITS"] = str(cap)
        modes = [(1, 32), (8, 32), (8, 128)]
        for trial in [-1, 0, 1, 2]:
            b = int(trial == -1)
            for w, mib in modes[trial:] + modes[:trial]:
                os.environ["RAYON_NUM_THREADS"] = str(w)
                os.environ["PARITY_BATCH"] = f"{w},{mib}"
                local, values, stats = native(
                    worker,
                    tmp,
                    N,
                    edges,
                    POINTS[::-1] if b else POINTS,
                    len(back),
                    "refine",
                )
                assert stats[0] == len(reps)
                assert stats[2] <= stats[-2] <= mib << 20
                e = np.abs(local - refs[back, b, :])
                d = np.abs(values - (total[::-1] if b else total))
                errors = [e[:, 0].max(), e[:, 1:].max(), d[:, 0].max(), d[:, 1:].max()]
                assert e.max() < 2e-12 and d.max() < 2e-9
                h = digest(local, values)
                assert hashes.setdefault(b, h) == h
                if seed == 311:
                    assert prev[b] == h
                out.writerow(
                    [seed, cap, trial, b, w, mib, *stats, *errors, h, *values[0]]
                )
                sys.stdout.flush()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as t:
        dict(reference=refs, admission=admission, trials=trials)[sys.argv[1]](
            Path(sys.argv[2]), Path(t)
        )
