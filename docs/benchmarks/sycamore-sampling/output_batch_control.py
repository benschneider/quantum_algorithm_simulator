"""Compare completed open-output contractions against independent fixed words."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from statistics import median
from time import perf_counter

import cotengra as ct
import numpy as np

from amplitude_slicing import EDITOR, MIB, dimensions, network, peak_rss_mib, tree_info
from output_root import root_for_outputs


WORD = 0x12ADFB4480DB3
CAP = 48 * MIB


def form(circuit, depth, word, wires=()):
    inputs, tensors, scalar = network(
        circuit, depth, output_word=word, open_wires=wires
    )
    counts = Counter(i for row in inputs for i in row)
    output = [
        ct.get_symbol(i) for i in sorted(i for i, count in counts.items() if count == 1)
    ]
    return [list(map(ct.get_symbol, row)) for row in inputs], output, tensors, scalar


def compare(depth, wires, mode, repetitions):
    data = EDITOR.read_bytes()
    circuit = json.loads(data)
    start = perf_counter()
    rows, _, _, _ = form(circuit, depth, WORD)
    optimizer = ct.RandomGreedyOptimizer(
        max_repeats=24, seed=418, parallel=False, accel=False
    )
    tree = optimizer.search(rows, "", dimensions(rows))
    while 16 * tree.peak_size() > 32 * MIB:
        tree.slice_(target_slices=2, seed=81 + len(tree.sliced_inds))
    tree = root_for_outputs(tree, rows, "", CAP)
    if tree is None:
        raise ValueError("Fixed contraction exceeds tensor limit")
    fixed_planning_s = perf_counter() - start
    all_words = []
    for bits in np.ndindex(*(2 for _ in wires)):
        word = WORD
        for w, bit in zip(wires, bits):
            word = (word & ~(1 << w)) | (bit << w)
        all_words.append(word)
    start = perf_counter()
    if mode == "separate":
        datasets = []
        for word in all_words:
            ix, _, arr, s = form(circuit, depth, word)
            if ix != rows:
                raise ValueError("Fixed word changed the network topology")
            datasets.append((arr, s))
    else:
        ix, keys, arr, s = form(circuit, depth, WORD, wires)
        if mode == "rooted":
            tree = root_for_outputs(tree, ix, keys, CAP)
        else:
            original = tree
            tree = ct.ContractionTree.from_path(
                ix, keys, dimensions(ix), ssa_path=original.get_ssa_path()
            )
            for index in original.sliced_inds:
                tree.remove_ind_(index)
        datasets = [(arr, s)]
    additional_setup_s = perf_counter() - start
    result = {
        "step": depth,
        "base_hex": hex(WORD),
        "wires": wires,
        "mode": mode,
        "source_sha256": sha256(data).hexdigest(),
        "fixed_plan_seconds": fixed_planning_s,
        "additional_setup_seconds": additional_setup_s,
    }
    if tree is None or 16 * tree.peak_size() > CAP:
        return {**result, "status": "over_tensor_limit"}
    trials = []
    for trial in range(repetitions):
        start = perf_counter()
        values = np.asarray(
            [
                scale * tree.contract(arr, backend="numpy", autojit=False)
                for arr, scale in datasets
            ]
        ).reshape(-1)
        trials.append(perf_counter() - start)
    return {
        **result,
        "status": "complete",
        "numeric_seconds": trials,
        "median_numeric_seconds": median(trials),
        "worker_peak_mib": peak_rss_mib(),
        "per_contraction": tree_info(tree),
        "amplitudes": [[z.real, z.imag] for z in values],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["separate", "same-root", "rooted"])
    parser.add_argument("--step", type=int, default=29)
    parser.add_argument("--wires", type=int, nargs="+", required=True)
    parser.add_argument("--trials", type=int, default=3)
    args = parser.parse_args()
    if sorted(set(args.wires)) != args.wires:
        parser.error("Specify output wires once each, in ascending order")
    print(
        json.dumps(
            compare(args.step, args.wires, args.mode, args.trials), allow_nan=False
        )
    )
