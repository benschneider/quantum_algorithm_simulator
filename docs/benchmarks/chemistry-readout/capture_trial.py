"""Save the final verified 60-orbital trial at 0.75 Å as little-endian angles."""

import csv
import hashlib
import subprocess
import sys
from pathlib import Path

import trial_sweep as sweep  # sets the numerical thread count
import numpy as np
from pair_orbitals import branch_angles


def capture(worker, destination):
    basis, distance = "cc-pvqz", 0.75
    with (sweep.HERE / "trial-reference.csv").open() as source:
        ref = next(
            r for r in csv.DictReader(source)
            if r["basis"] == basis and float(r["angstrom"]) == distance
        )
    last = None
    with subprocess.Popen([worker, "12"], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as p:
        assert p.stdout.read(1) == b"R"

        def prepare(vector, stats):
            nonlocal last
            last = vector.copy()
            return sweep.cached(p, vector, stats)

        stats = dict(encode_s=0.0, native_api_s=0.0, digests=[])
        energy, _ = sweep.point(distance, prepare, basis, stats)
    assert p.returncode == 0
    digest = hashlib.sha256("".join(stats["digests"]).encode()).hexdigest()
    assert digest == ref["trial_digest"] and energy == float(ref["energy_Eh"])
    populated = np.pad(last, (0, 4096 - len(last)))
    angles = np.concatenate(list(branch_angles(populated))).astype("<f8")
    with Path(destination).open("xb") as out:
        angles.tofile(out)


if __name__ == "__main__":
    capture(*sys.argv[1:])
