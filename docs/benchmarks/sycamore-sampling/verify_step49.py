"""Re-sum the archived step-49 journal and verify its independent control values."""

import gzip
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def verify():
    record = json.loads((HERE / "restore-cuts.json").read_bytes())
    journal = gzip.decompress((HERE / "step49-slices.jsonl.gz").read_bytes())
    full = record["full"]
    if hashlib.sha256(journal).hexdigest() != full["journal_sha256"]:
        raise ValueError("The archived journal checksum differs")
    header, *rows = map(json.loads, journal.splitlines())
    if header != record["header"] or [r["slice"] for r in rows] != list(
        range(header["slices"])
    ):
        raise ValueError("The journal is incomplete or from a different plan")
    path = HERE.parents[2] / "crates/quantsim_core/circuits/sycamore_sampling_53.json"
    if hashlib.sha256(path.read_bytes()).hexdigest() != header["sha256"]:
        raise ValueError("Circuit checksum differs")
    plan = json.loads((HERE / "reselected-step49-tree.json").read_bytes())
    payload = json.dumps([plan["path"], plan["cuts"]], separators=(",", ":")).encode()
    if hashlib.sha256(payload).hexdigest() != header["plan_hash"]:
        raise ValueError("Contraction path or fixed indices differ")
    total = [math.fsum(r["amp"][k] for r in rows) for k in (0, 1)]
    if total != full["amplitude"] or abs(complex(*total)) ** 2 != full["probability"]:
        raise ValueError("Summed amplitude or probability differs")
    for control in record["reference"]["partials"]:
        i = control["slice"]
        expected = complex(*control["published_cirq"])
        if abs(complex(*rows[i]["amp"]) - expected) > 1e-12 * abs(expected):
            raise ValueError(f"Slice {i} differs from its Cirq control")
    return dict(
        slices=len(rows),
        amplitude=total,
        probability=full["probability"],
        source_control_slices=[r["slice"] for r in record["reference"]["partials"]],
    )


if __name__ == "__main__":
    print(json.dumps(verify()))
