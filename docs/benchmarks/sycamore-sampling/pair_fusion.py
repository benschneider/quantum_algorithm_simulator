"""Reassociate adjacent small matrix applications in a sliced contraction tree."""

import argparse
import json
import math
from pathlib import Path
from time import perf_counter

import cotengra as ct

from amplitude_slicing import EDITOR, dimensions, network, peak_rss_mib, tree_info


def prepare(depth, min_bytes, circuit=None):
    labels, arrays, scalar = network(circuit or json.loads(EDITOR.read_bytes()), depth)
    labels = [[ct.get_symbol(i) for i in row] for row in labels]
    saved = json.loads(
        Path(__file__).with_name(f"next_amplitude_{depth}_tree.json").read_text()
    )

    original = ct.ContractionTree.from_path(
        labels, "", dimensions(labels), ssa_path=saved["path"]
    )
    for cut in saved["cuts"]:
        original.remove_ind_(cut)
    tree, count = fuse_pairs(original, min_bytes)
    return original, tree, arrays, scalar, count


def fuse_pairs(original, min_bytes):
    """Reassociate binary pairwise networks, retaining every sliced index."""
    walk = list(original.traverse())
    pairs = {}
    candidates = []
    for parent, left, right in walk:
        small, large = sorted((left, right), key=lambda n: original.get_size(n))
        a, b = set(original.get_legs(small)), set(original.get_legs(large))
        if len(a) != 4 or len(a & b) != 2:
            continue
        if large in pairs:
            first, data = pairs[large]
            # A shared index lets the two operators compose directly, even if
            # their operations touch only one common wire.
            if (
                a.intersection(original.get_legs(first))
                and 16 * original.get_size(large) >= min_bytes
            ):
                candidates.append((parent, large, small, first, data))
        pairs[parent] = (small, large)
    # Pick disjoint internal operations, giving priority to large temporaries.
    replacements = {}
    skipped = set()
    for parent, inner, second, first, data in sorted(
        candidates, key=lambda c: -original.get_size(c[1])
    ):
        if inner in replacements or parent in skipped:
            continue
        replacements[parent] = (first, second, data)
        skipped.add(inner)
    numbers = {n: j for j, n in enumerate(original.gen_leaves())}
    path = []

    def merge(a, b):
        idx = original.N + len(path)
        path.append((a, b))
        return idx

    for parent, left, right in walk:
        if parent in skipped:
            continue
        if parent in replacements:
            first, second, data = replacements[parent]
            op = merge(numbers[first], numbers[second])
            numbers[parent] = merge(op, numbers[data])
        else:
            numbers[parent] = merge(numbers[left], numbers[right])
    t = ct.ContractionTree.from_path(
        original.inputs, original.output, original.size_dict, ssa_path=path
    )
    for info in original.sliced_inds.values():
        t.remove_ind_(info.ind, project=info.project)
    assert t.sliced_inds == original.sliced_inds
    return t, len(replacements)


def refine_for_writes(tree, weight):
    return tree.subtree_reconfigure(
        minimize=f"combo-{weight}" if weight else "flops",
        subtree_size=8,
        maxiter=256,
        select="random",
        weight_what="size",
        seed=311,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("depth", type=int, choices=(45, 49))
    parser.add_argument("--min-mib", type=int, default=4)
    parser.add_argument(
        "--mode", choices=("plan", "original", "fused", "traffic"), default="plan"
    )
    parser.add_argument(
        "--write-weight",
        type=int,
        choices=(0, 2, 16, 64),
        default=16,
        help="multiplication equivalents charged per written tensor entry in traffic mode",
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--all", action="store_true", help="sum every slice for a full amplitude"
    )
    group.add_argument("--slices", type=int, nargs="+", default=[0])
    args = parser.parse_args()
    orig, new, arrays, scalar, n = prepare(args.depth, args.min_mib << 20)
    print(
        json.dumps(
            dict(
                depth=args.depth,
                fused_pairs=n,
                min_mib=args.min_mib,
                original=tree_info(orig),
                fused=tree_info(new),
            )
        ),
        flush=True,
    )
    if args.mode == "plan":
        return
    t = new if args.mode == "fused" else orig
    if args.mode == "traffic":
        start = perf_counter()
        t = refine_for_writes(orig, args.write_weight)
        print(
            json.dumps(
                dict(
                    write_weight=args.write_weight,
                    plan_seconds=perf_counter() - start,
                    plan=tree_info(t),
                    total_written_bytes=16 * int(t.total_write()),
                )
            ),
            flush=True,
        )
    assert 16 * t.peak_size() <= 1280 * 2**20
    parts = []
    run_start = perf_counter()
    for i in range(t.nslices) if args.all else args.slices:
        start = perf_counter()
        value = (
            complex(t.contract_slice(arrays, i, backend="numpy", autojit=False))
            * scalar
        )
        parts.append(value)
        print(
            json.dumps(
                dict(
                    mode=args.mode,
                    slice=i,
                    real=value.real,
                    imag=value.imag,
                    seconds=perf_counter() - start,
                    rss_mib=peak_rss_mib(),
                )
            ),
            flush=True,
        )

    if args.all:
        print(
            json.dumps(
                dict(
                    full_amplitude=[
                        math.fsum(z.real for z in parts),
                        math.fsum(z.imag for z in parts),
                    ],
                    seconds=perf_counter() - run_start,
                    rss_mib=peak_rss_mib(),
                    slices=t.nslices,
                )
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
