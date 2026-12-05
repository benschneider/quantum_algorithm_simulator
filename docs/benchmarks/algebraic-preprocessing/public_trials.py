"""Bounded macOS comparison of the public amplitude API and two predicate kernels."""

import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile
import time

from probe import circuit, trajectory_reference

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
from run import build, THREADS  # noqa: E402 (sibling benchmark helper)

FAMILIES = ("affine", "products", "implications", "mixed-quadratic", "planted-clauses")
METHODS = ("public", "affine", "implication", "hybrid")


def fixture(n, family, seed):
    if family.startswith("chained-"):
        # Compute bits from prior ancillas, then feed them back into data.
        rng = random.Random(seed)
        body, target = [], [0] * n
        for i in range(n):
            control = n + i - 1 if i else (n - 1)
            body.append((control, i, n + i))
            body.append(((i + 1) % n, n + i))
        for i in range(n):
            a, b = rng.sample(range(n, 2 * n), 2)
            body.append((a, b, i))
        order = list(range(2 * n))
        if seed != 121:
            rng.shuffle(order)
        lines = [f"H {order[q]}" for q in range(n)]
        for gate in body:
            lines.append(("CCX " if len(gate) == 3 else "CX ") + " ".join(str(order[q]) for q in gate))
        lines.extend(f"H {order[q]}" for q in range(n))
        if family == "chained-edited":
            # This CX has zero control on the initial state. H on its target now
            # occurs inside a reversible wire history, so the fast path must decline.
            lines.insert(0, f"CX {order[0]} {order[1]}")
        return body, target, order, lines
    if family == "planted-clauses":
        # Held-out connected topology and predicate signs are both seed-dependent.
        # Exclude one assignment per edge, retaining a planted satisfying path.
        topology = random.Random(4001 + seed)
        witness = topology.getrandbits(n)
        edges = {(topology.randrange(j), j) for j in range(1, n)}
        while len(edges) < n + n // 3:
            edges.add(tuple(sorted(topology.sample(range(n), 2))))
        body, target = [], []
        for a, b in sorted(edges):
            chosen = topology.choice(
                [
                    p
                    for p in range(4)
                    if p != ((witness >> a) & 1) + 2 * ((witness >> b) & 1)
                ]
            )
            flip_a, flip_b = 1 ^ (chosen & 1), 1 ^ (chosen >> 1)
            t = n + len(target)
            body.append((a, b, t))
            if flip_a:
                body.append((b, t))
            if flip_b:
                body.append((a, t))
            target.append(flip_a * flip_b)
    else:
        body, target = circuit(n, family)
    words = n + len(target)
    order = list(range(words))
    rng = random.Random(seed)
    if seed != 121:
        rng.shuffle(order)
        # All middle gates have data controls and ancilla targets; they commute.
        body = body.copy()
        rng.shuffle(body)
    lines = [f"H {order[q]}" for q in range(n)]
    for *controls, anc in body:
        kind = "CX" if len(controls) == 1 else "CCX"
        lines.append(kind + " " + " ".join(str(order[q]) for q in [*controls, anc]))
    lines.extend(f"H {order[q]}" for q in range(n))
    return body, target, order, lines


def lookups(n, body, target, order, seed, count, mix):
    rng = random.Random(seed)
    queries = [0, *rng.sample(range(1, 1 << n), count - 1)]
    canonical = sum(b << i for i, b in enumerate(target))
    goals = [canonical]
    if mix:
        for _ in range(count - 1):
            x = rng.randrange(1 << n)
            v = 0
            for *controls, t in body:
                if all(x >> q & 1 for q in controls):
                    v ^= 1 << (t - n)
            goals.append(v)
    else:
        goals *= count
    addresses = []
    nums = [None] * count
    for b in set(goals):
        indices = [i for i, t in enumerate(goals) if b == t]
        obs = [b >> q & 1 for q in range(len(target))]
        values = trajectory_reference(n, body, obs, [queries[i] for i in indices])
        for i, num in zip(indices, values):
            nums[i] = num
    for low, b in zip(queries, goals):
        logical = low | b << n
        addresses.append(sum(((logical >> q) & 1) << p for q, p in enumerate(order)))
    return addresses, nums, len(set(goals))


def chained_lookups(n, body, target, order, seed, count, mix):
    import numpy as np

    # Each NumPy element is one computational basis path through the reversible circuit.
    paths = np.arange(1 << n, dtype=np.uint64)
    for *controls, t in body:
        mask = sum(1 << q for q in controls)
        paths ^= ((paths & mask) == mask).astype(np.uint64) << t
    rng = random.Random(seed)
    goals = [int(paths[rng.randrange(len(paths))]) >> n if mix else 0 for _ in range(count)]
    keys, numerators = [], []
    for i, goal in enumerate(goals):
        y = 0 if i == 0 else rng.randrange(1 << n)
        hits = paths[(paths >> n) == goal]
        numerators.append(len(hits) - 2 * int((np.bitwise_count(hits & y) & 1).sum()))
        word = y | (goal << n)
        keys.append(sum(((word >> q) & 1) << p for q, p in enumerate(order)))
    return keys, numerators, len(set(goals))


def run_one(exe, args):
    with subprocess.Popen(
        [exe, *map(str, args)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=os.environ | THREADS,
    ) as child:
        start = time.monotonic()
        while True:
            pid, status, usage = os.wait4(child.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic() - start > 5:
                child.kill()
                _, status, usage = os.wait4(child.pid, 0)
                break
            time.sleep(0.001)
        child.returncode = os.waitstatus_to_exitcode(status)
        wall = 1000 * (time.monotonic() - start)
        peak = usage.ru_maxrss / 2**20
        assert peak <= 256, peak
        plan = child.stderr.read().strip()
        if child.returncode in (86, 87, -9):
            result = {86: "heap-cap", 87: "RSS-cap", -9: "timeout"}[child.returncode]
            return result, plan, "", None, wall, peak
        if child.returncode:
            raise RuntimeError((args, child.returncode, plan))
        route, ms = child.stdout.read().strip().split(",")
        return "ok", plan, route, float(ms), wall, peak


def main(dest, worker, repeats, methods=METHODS, families=FAMILIES):
    if sys.platform != "darwin":
        raise ValueError("the allocator/RSS guard requires macOS")
    with tempfile.TemporaryDirectory() as tmp, dest.open("w", newline="") as f:
        root = Path(tmp)
        if worker is None:
            worker = build(root, HERE / "public_lookup.rs", extra_crates=("libc",))
        exe_hash = hashlib.sha256(worker.read_bytes()).hexdigest()
        gates, queries, out = (root / s for s in ("gates", "queries", "out"))
        csvout = csv.writer(f, lineterminator="\n")
        csvout.writerow(
            "data wires gates family seed queries anc_groups layout trial method status plan route lookup_ms process_ms peak_mib max_abs_error positive negative zero oracle_sha256 worker_sha256".split()
        )
        for n in ((6,) if families == ("chained-edited",) else (6, 12, 18)):
            for family in families:
                for seed in (121,) if n == 6 else (121, 197, 311):
                    body, target, order, steps = fixture(n, family, seed)
                    gates.write_text("\n".join(steps))
                    for count, mix in ((1, False), (32, False), (32, True)):
                        reference = chained_lookups if family.startswith("chained-") else lookups
                        addr, nums, groups = reference(
                            n, body, target, order, seed, count, mix
                        )
                        queries.write_text("\n".join(map(str, addr)))
                        digest = hashlib.sha256(
                            struct.pack(f"<{count}i", *nums)
                        ).hexdigest()
                        for trial in range(repeats):
                            shift = (seed + trial + len(steps)) % len(methods)
                            for method in methods[shift:] + methods[:shift]:
                                out.unlink(missing_ok=True)
                                status, plan, route, ms, wall, peak = run_one(
                                    worker, [len(order), gates, queries, out, method]
                                )
                                err = None
                                if status == "ok":
                                    if family == "chained-edited":
                                        assert route != "BooleanPaths"
                                    data = out.read_bytes()
                                    assert len(data) == 16 * count
                                    errors = []
                                    for (re, im), num in zip(
                                        struct.iter_unpack("<dd", data), nums
                                    ):
                                        error = abs(complex(re, im) - num / (1 << n))
                                        assert (
                                            math.isfinite(error)
                                            and error * (1 << n) < 0.05
                                        )
                                        if route in ("affine", "implication", "BooleanPaths"):
                                            assert error == 0
                                        errors.append(error)
                                    err = max(errors)
                                else:
                                    assert method in ("public", "hybrid"), (
                                        status,
                                        method,
                                    )
                                csvout.writerow(
                                    [
                                        n,
                                        len(order),
                                        len(steps),
                                        family,
                                        seed,
                                        count,
                                        groups,
                                        "mixed" if mix else "fixed",
                                        trial + 1,
                                        method,
                                        status,
                                        plan,
                                        route,
                                        ms,
                                        round(wall, 4),
                                        round(peak, 4),
                                        err,
                                        sum(v > 0 for v in nums),
                                        sum(v < 0 for v in nums),
                                        nums.count(0),
                                        digest,
                                        exe_hash,
                                    ]
                                )
                        f.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--worker", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--public-only", action="store_true")
    parser.add_argument("--chained", action="store_true", help="check reversible middles that overwrite data and use computed controls")
    parser.add_argument("--near-miss", action="store_true", help="insert a reversible gate before the first H layer")
    args = parser.parse_args()
    families = ("chained-edited",) if args.near_miss else ("chained-oracle",) if args.chained else FAMILIES
    methods = ("public",) if args.public_only or args.chained or args.near_miss else METHODS
    main(args.output, args.worker, args.repeats, methods, families)
