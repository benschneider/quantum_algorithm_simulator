"""Screen a consecutive validation set, retaining both route and output digest."""

import csv
import hashlib
from pathlib import Path
import sys
import tempfile

from block_trials import addresses
from random_block_scaling import random_gates
from run import measured


def screen(before, after):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("seed old_method new_method old_digest new_digest".split())
    with tempfile.TemporaryDirectory() as tmp:
        gates, q, values = [Path(tmp) / s for s in ("gates", "q", "out")]
        q.write_text("\n".join(map(str, addresses(22, 256, "scattered"))))
        for seed in range(1500, 1564):
            gates.write_text("\n".join(random_gates("shuffled", seed)))
            methods, digests = [], []
            for worker in (before, after):
                (method, _), _, _ = measured([worker, 22, gates, q, values], 4)
                raw = values.read_bytes()
                assert len(raw) == 4096
                methods.append(method)
                digests.append(hashlib.sha256(raw).hexdigest())
            assert methods == ["Compact", "Blocks"] or (
                methods[0] == methods[1] and digests[0] == digests[1]
            )
            out.writerow([seed, *methods, *digests])


if __name__ == "__main__":
    screen(*map(Path, sys.argv[1:]))
