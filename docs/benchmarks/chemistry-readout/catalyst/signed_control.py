"""Independent non-molecular control for the ideal conditional rotation tree."""

import tempfile
from pathlib import Path

import numpy as np

from water_cycle import HERE, build, prepare


def check(worker):
    print("wires,seed,mode,median_us,l2_error")
    for width in (6, 9, 12):
        for seed in (311, 312, 313):
            x = np.random.default_rng(seed).standard_normal(1 << width)
            x /= np.linalg.norm(x)
            modes = ("circuit", "ideal") if seed % 2 else ("ideal", "circuit")
            for mode in modes:
                y, _, us = prepare(worker, x, mode)
                error = np.linalg.norm(y - x)
                assert error < (1e-12 if mode == "ideal" else 1e-4)
                print(f"{width},{seed},{mode},{us:.3f},{error:.8g}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(build(Path(tmp), HERE.parent / "trial_worker.rs"))
