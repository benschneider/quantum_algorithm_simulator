"""Compare fresh public batches on the original, shuffled and layered 22-wire circuits."""

import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

from run import fixture, PROBES, HERE
from block_trials import addresses
from random_block_scaling import random_gates
from thread_scaling import measured


def standard_cases(boundary):
    for family in ("original", "layers", "shuffled"):
        seeds = (53, 197, 311) if family == "original" else (701, 809, 997)
        if boundary and family == "shuffled":
            seeds += tuple(range(1200, 1212))
        for seed in seeds:
            yield family, seed


def compare(before, after, *, boundary=False, cases=None, rounds=4):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "family seed workers trial build method ms peak_MiB qulacs_error batch_digest shots_digest".split()
    )
    with tempfile.TemporaryDirectory() as tmp:
        gates, queries, output, samples = [
            Path(tmp) / p for p in ("gates", "queries", "out", "shots")
        ]
        queries.write_text("\n".join(map(str, addresses(22, PROBES, "scattered"))))
        if cases is None:
            cases = standard_cases(boundary)
        for family, seed in cases:
            ops = (
                fixture(22, seed, "mixed")
                if family == "original"
                else random_gates(family, seed)
            )
            gates.write_text("\n".join(ops))
            subprocess.run(
                [
                    sys.executable,
                    HERE / "run.py",
                    "worker",
                    "22",
                    gates,
                    queries,
                    output,
                ],
                check=True,
                stdout=sys.stderr,
            )
            reference = np.fromfile(output, "<c16")
            assert reference.shape == (PROBES,) and np.isfinite(reference).all()
            expected = {}
            shots = None
            for trial in range(-1, rounds):
                order = 1 if trial % 2 == 0 else -1
                for w in (1, 4)[::order]:
                    for side, worker in [("before", before), ("after", after)][::order]:
                        command = [worker, 22, gates, queries, output]
                        if trial == -1:
                            command.append(samples)
                        (method, t), _, peak = measured(command, w)
                        raw = output.read_bytes()
                        assert len(raw) == 16 * PROBES
                        assert (method, raw) == expected.setdefault(side, (method, raw))
                        if len(expected) == 2:
                            a, b = expected["before"], expected["after"]
                            assert a == b or (
                                boundary and a[0] == "Compact" and b[0] == "Blocks"
                            )
                        error = np.max(
                            np.abs(np.frombuffer(raw, dtype="<c16") - reference)
                        )
                        assert error < (1e-12 if method == "Blocks" else 1e-7)
                        digest = ""
                        if trial == -1:
                            data = samples.read_bytes()
                            assert len(data) == 3 * 256 * 16
                            if shots is None:
                                shots = data
                            assert shots == data
                            digest = hashlib.sha256(data).hexdigest()
                        out.writerow(
                            (
                                family,
                                seed,
                                w,
                                trial,
                                side,
                                method,
                                t,
                                peak,
                                error,
                                hashlib.sha256(raw).hexdigest(),
                                digest,
                            )
                        )


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
