"""Compare native public lookups with exact forward enumeration across asymmetric H layers."""

import argparse
import csv
import hashlib
import math
from pathlib import Path
import random
import struct
import tempfile

import numpy as np

from public_trials import HERE, build, run_one


def workload(d, h, seed, separate=False, edit=False, uniform=False):
    rng = random.Random(seed)
    wires = d + 3
    if uniform:
        middle = [(q, (q + 1) % d, (q + 2) % d) for q in range(d)]
        middle.extend(tuple(rng.sample(range(d), 3)) for _ in range(d))
    elif separate:
        middle = [(2 * j, 2 * j + 1, d + j) for j in range(3)]
    else:
        middle = [(0, 1, d)]
        for q in range(1, d):
            middle.extend([(q, d + (q % 3), (q + 1) % d), (q, (q + 1) % d, d + q % 3)])
        for _ in range(d):
            middle.append(tuple(rng.sample(range(wires), rng.choice([2, 3]))))
    # A CX controlled by a zero ancilla before the input H leaves amplitudes
    # unchanged but makes the H on its target interior to a wire's gate history.
    prefix = [f"CX {d} 0"] if edit else []
    permutation = list(range(wires))
    rng.shuffle(permutation)
    finals = rng.sample(range(d), h)
    gates = prefix + [f"H {q}" for q in range(d)]
    gates += [
        ("CCX" if len(g) == 3 else "CX") + " " + " ".join(map(str, g)) for g in middle
    ]
    gates += [f"H {q}" for q in finals]
    steps = []
    for line in gates:
        gate, *qs = line.split()
        steps.append(" ".join([gate, *(str(permutation[int(q)]) for q in qs)]))
    paths = np.arange(1 << d, dtype=np.uint32)
    for *controls, t in middle:
        mask = sum(1 << q for q in controls)
        paths ^= ((paths & mask) == mask).astype(np.uint32) << t
    return steps, paths, permutation, sum(1 << q for q in finals)


def queries(paths, permutation, mask, layout, seed, count):
    rng = random.Random(seed + 91)
    all_bits = (1 << len(permutation)) - 1
    observed = all_bits ^ mask
    common = int(paths[rng.randrange(len(paths))]) & observed
    logical = []
    for _ in range(count):
        target = (
            common
            if layout == "shared"
            else int(paths[rng.randrange(len(paths))]) & observed
        )
        logical.append(target | (rng.randrange(all_bits + 1) & mask))
    logical[-1] = logical[0]
    remaining = paths & observed
    numerators = {}
    for target in {q & observed for q in logical}:
        hits = paths[remaining == target]
        for q in {q for q in logical if q & observed == target}:
            parity = np.bitwise_count(hits & q & mask) & 1
            numerators[q] = len(hits) - 2 * int(parity.sum())
    addresses = [
        sum(((q >> j) & 1) << p for j, p in enumerate(permutation)) for q in logical
    ]
    return (
        addresses,
        [numerators[q] for q in logical],
        len({q & observed for q in logical}),
    )


CASES = [
    ("basis output", 18, 0),
    ("sparse output H", 18, 3),
    ("nine output H", 18, 9),
    ("wide input", 22, 3),
    ("balanced", 14, 14),
    ("near crossover", 13, 12),
    ("uniform permutation", 16, 16),
    ("disjoint", 18, 3),
    ("interior H", 8, 2),
    ("large disjoint batch", 16, 3),
]


def compare(before, after, output):
    digests = {
        name: hashlib.sha256(exe.read_bytes()).hexdigest()
        for name, exe in [("before", before), ("after", after)]
    }
    with tempfile.TemporaryDirectory() as tmp, output.open("w", newline="") as sink:
        root = Path(tmp)
        gate_file, query_file, out = [
            root / name for name in ("gates", "queries", "out")
        ]
        fields = "family wires in_h out_h gates seed layout queries groups trial build status route ms rss_mib max_abs_error numerator_digest worker_sha256".split()
        writer = csv.DictWriter(sink, fields, lineterminator="\n")
        writer.writeheader()
        for family, d, h in CASES:
            for seed in (121, 311):
                steps, paths, permutation, mask = workload(
                    d,
                    h,
                    seed,
                    family in ("disjoint", "large disjoint batch"),
                    family == "interior H",
                    family == "uniform permutation",
                )
                gate_file.write_text("\n".join(steps))
                for layout in ("shared", "varied"):
                    if family == "large disjoint batch" and layout == "shared":
                        continue
                    count = 4096 if family == "large disjoint batch" else 32
                    addresses, nums, groups = queries(
                        paths, permutation, mask, layout, seed, count
                    )
                    query_file.write_text("\n".join(map(str, addresses)))
                    digest = hashlib.sha256(
                        struct.pack(f"<{len(nums)}i", *nums)
                    ).hexdigest()
                    scale = 2.0 ** (-0.5 * (d + h))
                    for trial in range(3):
                        methods = [("before", before), ("after", after)]
                        for name, exe in (
                            methods if trial % 2 == 0 else reversed(methods)
                        ):
                            status, _, route, ms, _, peak = run_one(
                                exe,
                                [
                                    len(permutation),
                                    gate_file,
                                    query_file,
                                    out,
                                    "public",
                                ],
                            )
                            error = ""
                            if status == "ok":
                                pairs = list(
                                    struct.iter_unpack("<dd", out.read_bytes())
                                )
                                assert len(pairs) == len(nums)
                                error = max(
                                    abs(complex(re, im) - num * scale)
                                    for (re, im), num in zip(pairs, nums)
                                )
                                assert math.isfinite(error) and error < 2e-8, (
                                    family,
                                    name,
                                    nums,
                                    error,
                                )
                                if route == "BooleanPaths":
                                    assert error < scale * 1e-12
                                if family in (
                                    "disjoint",
                                    "large disjoint batch",
                                    "uniform permutation",
                                    "interior H",
                                ):
                                    assert route != "BooleanPaths"
                            elif name == "after" or family != "wide input":
                                raise AssertionError((family, name, status))
                            writer.writerow(
                                dict(
                                    family=family,
                                    wires=len(permutation),
                                    in_h=d,
                                    out_h=h,
                                    gates=len(steps),
                                    seed=seed,
                                    layout=layout,
                                    queries=len(nums),
                                    groups=groups,
                                    trial=trial + 1,
                                    build=name,
                                    status=status,
                                    route=route,
                                    ms=ms,
                                    rss_mib=round(peak, 4),
                                    max_abs_error=error,
                                    numerator_digest=digest,
                                    worker_sha256=digests[name],
                                )
                            )
                    sink.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path)
    parser.add_argument("--before", type=Path)
    parser.add_argument("--after", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.build:
        args.build.mkdir(parents=True, exist_ok=True)
        build(args.build, HERE / "public_lookup.rs", extra_crates=("libc",))
    elif args.before and args.after and args.output:
        compare(args.before, args.after, args.output)
    else:
        parser.error("supply --build or --before, --after and --output")
