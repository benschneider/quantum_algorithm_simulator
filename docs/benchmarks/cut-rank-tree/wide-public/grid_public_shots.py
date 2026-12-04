"""Guard production shots and check exact Born samples on feasible grid controls."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

import numpy as np

from bench import HERE, build, run_one
from frontier_trials import core_edges, wider


def build_workers(core, dest):
    build(core, dest)
    deps = dest / "target/release/deps"
    command = [
        "rustc",
        "--edition=2021",
        "-C",
        "opt-level=3",
        HERE / "grid_shot_worker.rs",
        "-L",
        f"dependency={deps}",
        "-o",
        dest / "shots",
    ]
    for name in ("quantsim_core", "libc", "rand"):
        (lib,) = deps.glob(f"lib{name}-*.rlib")
        command.extend(("--extern", f"{name}={lib}"))
    subprocess.run(command, check=True)


def details(n, k, kind, order):
    wires = list(range(n))
    if order == "shuffled":
        random.Random(7031).shuffle(wires)
    rng = random.Random(9084 + k)
    phases = [rng.choice((1, 3, 5, 7)) for _ in wires]
    edges = core_edges(kind, k) + [(a, b) for a in range(k) for b in range(k, n)]
    return wires, phases, edges


def verify_reduced(n, wires, phases, edges, physical, shots, draws):
    # Local-bit ordering used by the single native connected factor. All
    # coefficient arithmetic through the final Walsh stage is integer.
    assert sorted(physical) == list(range(n))
    bits = np.arange(1 << n)
    local = [physical.index(q) for q in wires]
    exp = np.zeros(len(bits), dtype=np.int32)
    for i, p in zip(local, phases):
        exp += p * ((bits >> i) & 1)
    for a, b in edges:
        exp += 4 * ((bits >> local[a]) & (bits >> local[b]) & 1)
    coef = np.zeros((len(bits), 4), dtype=np.int32)
    coef[bits, exp % 4] = np.where(exp & 4, -1, 1)
    for i in range(n):
        chunk = coef.reshape(-1, 2, 1 << i, 4)
        left, right = chunk[:, 0].copy(), chunk[:, 1]
        chunk[:, 0], chunk[:, 1] = left + right, left - right
    a, b, c, d = coef.T
    p = ((a + (b - d) / math.sqrt(2)) ** 2 + (c + (b + d) / math.sqrt(2)) ** 2) / 4**n
    assert abs(p.sum() - 1.0) < 2e-14
    cdf = np.cumsum(p)
    reference = [
        sum(((int(y) >> j) & 1) << wire for j, wire in enumerate(physical))
        for y in np.searchsorted(cdf, draws, side="right")
    ]
    assert shots == reference


def run(before, after, output, pair_locations=False):
    seed = 137
    with tempfile.TemporaryDirectory() as tmp, output.open("w", newline="") as f:
        folder = Path(tmp)
        g, out = folder / "g", folder / "out"
        table = csv.writer(f, lineterminator="\n")
        fields = "register core family order final_H seed requested build status route peak_MiB shot_digest oracle_checked".split()
        table.writerow(fields + (["terminal_placement"] if pair_locations else []))
        for n, k, horizons in [(160, 60, (0, 1, 160)), (19, 18, (19,))]:
            for kind in ("grid6", "complement-grid6"):
                for order in ("logical", "shuffled"):
                    gates, _, _ = wider(n, kind, k, order)
                    wires, phases, edges = details(n, k, kind, order)
                    frozen, prior = {}, {}
                    placements = [("prefix", range(h)) for h in horizons]
                    if pair_locations and n == 160:
                        placements.extend(
                            [
                                ("core-neighbors", [0, 1]),
                                ("core-separated", [0, k - 1]),
                                ("core-and-exterior", [0, k]),
                                ("two-exterior", [k, k + 1]),
                            ]
                        )
                    for placement, targets in placements:
                        h = len(targets)
                        g.write_text(
                            "\n".join(
                                [*gates[:-n], *(f"H {wires[q]}" for q in targets)]
                            )
                        )
                        for label, worker in [("before", before), ("after", after)]:
                            status, route, _, _, rss, raw = run_one(
                                worker, n, g, str(seed), out
                            )
                            digest, checked = "", 0
                            if status == "ok":
                                lines = raw.decode().splitlines()
                                physical = json.loads(lines[0])
                                items = [s.split() for s in lines[1:]]
                                shots = [int(x[0]) for x in items]
                                assert len(shots) == 128 and all(
                                    x.bit_length() <= n for x in shots
                                )
                                digest = hashlib.sha256(
                                    "\n".join(str(x) for x in shots).encode()
                                ).hexdigest()
                                if h == 0:
                                    prior[label] = shots
                                elif h == 1:
                                    assert route == "CliffordDiagonal"
                                    q = wires[0]
                                    neigh = sum(
                                        1 << wires[b] for a, b in edges if a == 0
                                    )
                                    cosine = math.cos(phases[0] * math.pi / 4)
                                    for x, observed, (_, _, u) in zip(
                                        prior[label], shots, items, strict=True
                                    ):
                                        p1 = (
                                            1
                                            - cosine
                                            * (-1) ** ((x & neigh).bit_count() & 1)
                                        ) / 2
                                        assert (x & ~(1 << q)) | (
                                            int(float(u) < p1) << q
                                        ) == observed
                                    checked = len(shots)
                                elif n == 19:
                                    assert route == "Grouped"
                                    verify_reduced(
                                        n,
                                        wires,
                                        phases,
                                        edges,
                                        physical,
                                        shots,
                                        [float(x[1]) for x in items],
                                    )
                                    checked = len(shots)
                            else:
                                assert (
                                    n == 160
                                    and h >= 2
                                    and status
                                    in (
                                        "heap guard",
                                        "RSS guard",
                                    )
                                ), (n, k, kind, h, status)
                            if label == "before":
                                frozen[h] = status, digest
                            elif frozen[h][0] == "ok":
                                assert (status, digest) == frozen[h]
                            table.writerow(
                                (
                                    n,
                                    k,
                                    kind,
                                    order,
                                    h,
                                    seed,
                                    128,
                                    label,
                                    status,
                                    route,
                                    round(rss, 3),
                                    digest,
                                    checked,
                                )
                                + ((placement,) if pair_locations else ())
                            )
    print(output)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    b = sub.add_parser("build")
    b.add_argument("core", type=Path)
    b.add_argument("dest", type=Path)
    r = sub.add_parser("run")
    for name in ("before", "after", "output"):
        r.add_argument(name, type=Path)
    r.add_argument(
        "--pair-locations",
        action="store_true",
        help="also probe pairs inside and outside the core",
    )
    args = p.parse_args()
    if args.action == "build":
        build_workers(args.core.resolve(), args.dest.resolve())
    else:
        run(
            args.before.resolve(),
            args.after.resolve(),
            args.output.resolve(),
            args.pair_locations,
        )
