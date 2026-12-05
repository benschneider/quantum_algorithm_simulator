"""Check the five-layer cut objective and all derivatives for two bindings."""

import csv
import hashlib
import math
import os
from collections import Counter
from pathlib import Path
import subprocess
import sys
import tempfile

from network_sweep import HERE, cones, encode, graph, np
from planner_sweep import native
from workspace_sweep import digest

N, SEED, DEPTH = 4096, 311, 5
P = (0.43, 0.27, -0.61, 0.19, 0.72, -0.23, 0.39, 0.37, -0.49, 0.31)
POINTS = [P, tuple(a + 0.05 * math.sin(3 + i) for i, a in enumerate(P))]
FIELDS = ["cut"] + [f"g{i}" for i in range(10)]
REPRESENTATIVES = "78b0bc19c02601536a35dfa81064e5d66f895dc35fc74e67a81a85ccf2fadc01"


def certificate(key):
    """Return a relabeled circuit, including the readout and every layer."""
    n, layers = key
    adj = [[] for _ in range(n)]
    for i, j in layers[0][0]:
        adj[i].append(j)
        adj[j].append(i)
    colors = [int(i >= 2) for i in range(n)]
    while True:
        groups = [
            (c, tuple(sorted(colors[j] for j in adj[i]))) for i, c in enumerate(colors)
        ]
        ids = {k: j for j, k in enumerate(sorted(set(groups)))}
        new = [ids[k] for k in groups]
        if new == colors:
            break
        colors = new

    def permute(start):
        queue = [start, 1 - start]
        mapping = {v: i for i, v in enumerate(queue)}
        for i in queue:
            for j in sorted(adj[i], key=lambda j: (colors[j], j)):
                if j not in mapping:
                    mapping[j] = len(queue)
                    queue.append(j)
        assert sorted(mapping.values()) == list(range(n))
        assert {mapping[0], mapping[1]} == {0, 1}
        return tuple(
            (
                tuple(
                    sorted(tuple(sorted((mapping[a], mapping[b]))) for a, b in edges)
                ),
                tuple(sorted(mapping[w] for w in range(size))),
            )
            for edges, size in layers
        )

    return min(permute(0), permute(1))


def extract(worker, tmp):
    edges = graph(N, True, SEED)
    keys = Counter(cones(N, edges, DEPTH))
    (tmp / "edges").write_text(f"{N}\n" + "\n".join(f"{a} {b}" for a, b in edges))
    (tmp / "points").write_text(" ".join(map(str, P)))
    cmd = [worker, tmp / "edges", tmp / "points"]
    source = subprocess.check_output([*cmd, "keys"], text=True)
    assert source.splitlines() == [f"{v} {encode(k)}" for k, v in keys.items()]
    result = subprocess.check_output([*cmd, "classes"], text=True)
    mapping, rows = result.split("\n", 1)
    assert hashlib.sha256(rows.encode()).hexdigest() == REPRESENTATIVES
    back = list(map(int, mapping.split()))
    reps = {}
    certs = {}
    totals = Counter()
    for (key, count), j in zip(keys.items(), back, strict=True):
        permuted = certificate(key)
        assert certs.setdefault(j, permuted) == permuted
        reps.setdefault(j, key)
        totals[j] += count
    assert list(reps) == list(range(411))
    assert rows.splitlines() == [f"{totals[j]} {encode(k)}" for j, k in reps.items()]
    return edges, keys, back, list(reps.values()), list(totals.values())


def main(mode, worker, tmp, binding=None):
    edges, keys, back, reps, counts = extract(worker, tmp)
    ids = [(j, c, k[0]) for j, (k, c) in enumerate(zip(reps, counts, strict=True))]
    out = csv.writer(sys.stdout, lineterminator="\n")
    if mode == "reference":
        from torch_reference import evaluate

        out.writerow(["id", "count", "wires", *FIELDS])
        for info, k in zip(ids, reps, strict=True):
            vals = evaluate(k, POINTS[int(binding)])
            assert np.isfinite(vals).all()
            out.writerow([*info, *vals])
            sys.stdout.flush()
        return
    if mode == "certify":
        print(
            f"{len(edges)} edges, {len(keys)} keys, {len(reps)} certified representatives"
        )
        return
    assert mode == "trials"
    refs = []
    for b in (0, 1):
        a = np.loadtxt(HERE / "five" / f"reference-{b}.csv", delimiter=",", skiprows=1)
        assert np.array_equal(a[:, :3], ids)
        refs.append(a[back, 3:])
    # Sum the 1938 original multiplicities, with compensated precision.
    weights = np.array(list(keys.values()))
    totals = np.array([[math.fsum(col * weights) for col in a.T] for a in refs])
    out.writerow(
        "trial first_binding classes scope arena_bytes extract_ms compile_ms first_ms next_ms wall_ms worker_MiB local_cut_delta local_grad_delta total_cut_delta total_grad_delta sha256".split()
        + FIELDS
    )
    expected = {}
    for trial in (-1, 0, 1, 2):
        b = int(trial < 0)
        local, vals, stats = native(
            worker, tmp, N, edges, [POINTS[b], POINTS[1 - b]], len(keys), "refine"
        )
        assert local.shape == refs[b].shape and vals.shape == totals.shape
        delta = np.abs(local - refs[b])
        errors = np.abs(vals - totals[[b, 1 - b]])
        assert delta.max() < 2e-12 and errors.max() < 2e-9
        token = digest(local, vals)
        assert expected.setdefault(b, token) == token
        out.writerow(
            [
                trial,
                b,
                *stats,
                delta[:, 0].max(),
                delta[:, 1:].max(),
                errors[:, 0].max(),
                errors[:, 1:].max(),
                token,
                *vals[0],
            ]
        )
        sys.stdout.flush()


if __name__ == "__main__":
    os.environ.update(
        MAXCUT_ORDER="bfs", RAYON_NUM_THREADS="1", PARITY_BUFFERS="shared"
    )
    mode, worker, *rest = sys.argv[1:]
    with tempfile.TemporaryDirectory() as tmp:
        main(mode, worker, Path(tmp), *rest)
