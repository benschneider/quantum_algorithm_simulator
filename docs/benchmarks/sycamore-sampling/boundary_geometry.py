"""Compare physical distances with admissible contraction trees for pairs of output bits."""

import argparse
import hashlib
import json
from itertools import combinations
from math import dist

from amplitude_slicing import EDITOR
from output_batch_control import WORD, form
from output_root import root_for_outputs
from pair_fusion import prepare, refine_for_writes
from reselected_amplitude import reselect
from restore_cuts import TENSOR_LIMIT, score


def layout_pairs(positions):
    for a, b in combinations(range(len(positions)), 2):
        distance = dist(positions[a], positions[b])
        if distance == 1:
            band = "neighbors"
        elif distance < 5:
            band = "middle"
        else:
            band = "distant"
        yield band, a, b, distance


def survey(depth, circuit, pairs):
    fixed = prepare(depth, 0)[0]
    tree = refine_for_writes(fixed, 64) if depth == 45 else reselect(fixed)
    for band, a, b, distance in pairs:
        rows, outputs, _, _ = form(circuit, depth, WORD, (a, b))
        if len(outputs) != 2:
            raise ValueError("Opening the pair changed the number of output indices")
        batch = root_for_outputs(tree, rows, outputs, TENSOR_LIMIT)
        yield dict(
            depth=depth,
            band=band,
            pair=[a, b],
            distance=distance,
            score_ratio=score(batch) / score(tree) if batch is not None else None,
            live_bytes=16 * batch.peak_size() if batch is not None else None,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--depth", type=int, nargs="+", choices=(45, 49), default=(45, 49)
    )
    args = parser.parse_args()
    source = EDITOR.read_bytes()
    circuit = json.loads(source)
    pairs = list(layout_pairs(circuit["layout"]["positions"]))
    header = dict(
        sha256=hashlib.sha256(source).hexdigest(), tensor_cap_bytes=TENSOR_LIMIT
    )
    print(json.dumps(header), flush=True)
    for depth in args.depth:
        for result in survey(depth, circuit, pairs):
            print(json.dumps(result), flush=True)
