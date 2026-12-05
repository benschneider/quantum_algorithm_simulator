"""Capture verified H₂ inputs, or replay batch outputs through the optimizer."""

import csv
import hashlib
import subprocess
import sys
from contextlib import ExitStack
from pathlib import Path

import trial_sweep as sweep  # sets the numerical thread limits before importing numpy
from angle_workspace import AngleWorkspace


def run(folder, worker=None):
    with (sweep.HERE / "trial-reference.csv").open() as src:
        refs = {(r["basis"], float(r["angstrom"])): r for r in csv.DictReader(src)}
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["basis", "angstrom", "trials", "energy_Eh", "trial_digest"])
    for basis, n in sweep.SIZES.items():
        width = (n * n - 1).bit_length()
        workspace = AngleWorkspace(n * n)
        with ExitStack() as stack:
            mode = "xb" if worker else "rb"
            frames = stack.enter_context((folder / f"{n}.angles").open(mode))
            name = "reference" if worker else "batch"
            outputs = stack.enter_context((folder / f"{n}.{name}").open(mode))
            if worker:
                proc = stack.enter_context(
                    subprocess.Popen(
                        [worker, str(width)],
                        stdin=subprocess.PIPE,
                        stdout=subprocess.PIPE,
                    )
                )
                assert proc.stdout.read(1) == b"R"

            def prepare(vector, stats):
                frame = workspace.frame(vector)
                if worker:
                    frames.write(frame)
                    raw = sweep.cached(proc, vector, stats, workspace=workspace)
                    outputs.write(raw)
                    return raw
                assert frames.read(len(frame)) == frame
                return outputs.read(16 * (1 << width))

            for d in sweep.DISTANCES:
                stats = dict(encode_s=0.0, native_api_s=0.0, digests=[])
                energy, _ = sweep.point(d, prepare, basis, stats)
                digest = hashlib.sha256("".join(stats["digests"]).encode()).hexdigest()
                ref = refs[basis, d]
                assert digest == ref["trial_digest"] and energy == float(
                    ref["energy_Eh"]
                )
                assert len(stats["digests"]) == int(ref["trials"])
                out.writerow([basis, d, len(stats["digests"]), energy, digest])
            if not worker:
                assert not frames.read(1) and not outputs.read(1)
        if worker:
            assert proc.returncode == 0


if __name__ == "__main__":
    run(Path(sys.argv[1]), *sys.argv[2:])
