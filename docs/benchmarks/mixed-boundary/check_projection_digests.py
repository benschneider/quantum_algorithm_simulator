"""Compare current lookup and sampling against the saved search-budget outputs."""

import csv
import hashlib
from pathlib import Path
import sys
import tempfile

from block_trials import addresses
from random_block_scaling import random_gates
from run import HERE, fixture, measured


def check(worker, *, blocks_only=False):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("family seed workers method batch_digest shots_digest".split())
    with tempfile.TemporaryDirectory() as tmp:
        gates, q, values, shots = [
            Path(tmp) / s for s in ("gates", "q", "out", "shots")
        ]
        q.write_text("\n".join(map(str, addresses(22, 256, "scattered"))))
        count = 0
        for name in ("search-budget.csv", "search-budget-fallbacks.csv"):
            with (HERE / name).open() as source:
                for r in csv.DictReader(source):
                    if r["trial"] != "-1" or r["build"] != "after":
                        continue
                    if blocks_only and r["method"] != "Blocks":
                        continue
                    seed, f, w = int(r["seed"]), r["family"], int(r["workers"])
                    ops = (
                        fixture(22, seed, "mixed")
                        if f == "original"
                        else random_gates(f, seed)
                    )
                    gates.write_text("\n".join(ops))
                    (method, _), _, _ = measured(
                        [worker, 22, gates, q, values, shots], w
                    )
                    keys = [
                        hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in (values, shots)
                    ]
                    assert (method, *keys) == (
                        r["method"],
                        r["batch_digest"],
                        r["shots_digest"],
                    ), (f, seed, w)
                    out.writerow((f, seed, w, method, *keys))
                    count += 1
        assert count == (76 if blocks_only else 88)


if __name__ == "__main__":
    check(Path(sys.argv[1]), blocks_only=sys.argv[2:] == ["--blocks-only"])
