"""Check fixed and changing MPS wire positions on full-depth induced circuits."""
import argparse
import json
from pathlib import Path

from approx_sample import reduced_xeb
from depth_reference import load_circuit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    args = parser.parse_args()
    wires, moments = load_circuit(args.source)
    patches = {
        "first14": wires[:14],
        "last14": wires[-14:],
        "center4x5": [w for w in wires if 3 <= w.row <= 6 and 3 <= w.col <= 7],
    }
    assert len(patches["center4x5"]) == 20
    results = {}
    for name, patch in patches.items():
        results[name] = {
            "original_indices": [wires.index(w) for w in patch],
            "routes": {mode: reduced_xeb(patch, moments, mode, len(patch), (8, 32, 64))
                       for mode in ("restore", "retain", "planned")},
        }
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
