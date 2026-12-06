"""Nonmolecular controls with a prescribed ground state and known spectral gap."""

import csv
import sys
import tempfile
from pathlib import Path

import numpy as np

from variational import HERE, MODES, Tree, build, optimize


def run(tree):
    out = None
    for seed in (311, 312, 313):
        v = np.random.default_rng(seed).normal(size=128)
        v[0] = 0.0
        v /= np.linalg.norm(v)
        for overlap in (0.99, 0.1, 0.0):
            x = v * np.sqrt(1 - overlap**2)
            x[0] = overlap
            h = -np.outer(x, x)
            for mode in MODES:
                record = optimize(tree, h, mode, False)
                row = dict(
                    seed=seed,
                    overlap=overlap,
                    mode=mode,
                    error=record["energy"] + h[0, 0] + 1,
                    **record,
                )
                if out is None:
                    out = csv.DictWriter(
                        sys.stdout, fieldnames=list(row), lineterminator="\n"
                    )
                    out.writeheader()
                out.writerow(row)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        worker = build(
            Path(tmp), HERE / "pullback.rs", rustc_args=("--crate-type=cdylib",)
        )
        run(Tree(worker))
