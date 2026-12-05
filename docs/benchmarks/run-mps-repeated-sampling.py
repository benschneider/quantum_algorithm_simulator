"""Compare scoped MPS sampling to direct calls on old and current workers."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("before", type=Path)
parser.add_argument("current", type=Path)
parser.add_argument("out", type=Path)
parser.add_argument("--compare-prepared", action="store_true",
                    help="compare the prepared sampler in both executable revisions")
args = parser.parse_args()
args.out.mkdir(exist_ok=True, parents=True)
cases = [("chain", 64, shots) for shots in (1, 16, 256)]
cases += [(fixture, width, 16) for fixture, width in [
    ("reverse", 64), ("shallow", 65), ("bell", 64), ("alternating", 64)]]
engines = [("frozen", args.before, "direct"), ("direct", args.current, "direct"),
           ("prepared", args.current, "prepared")]
if args.compare_prepared:
    engines = [("frozen_prepared", args.before, "prepared"),
               ("current_prepared", args.current, "prepared")]
report = "mps-conditional" if args.compare_prepared else "mps-repeated"


def run(engine, case, trace=None):
    name, binary, mode = engine
    fixture, width, shots = case
    cmd = [str(binary.resolve()), fixture, str(width), str(shots), "16", mode]
    if trace:
        cmd.append(str(trace))
    with subprocess.Popen(cmd, env={**os.environ, "RAYON_NUM_THREADS": "1"},
                          stdout=subprocess.PIPE, text=True) as child:
        output = child.stdout.read()
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
        if child.returncode:
            raise RuntimeError((cmd, child.returncode))
    fields = output.strip().split(",")
    assert len(fields) == 12
    fields[2] = name
    rss = int(usage.ru_maxrss) * (1 if sys.platform == "darwin" else 1024)
    return fields + [rss]


with tempfile.TemporaryDirectory() as tmp, (args.out / f"{report}-verification.csv").open("x") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(["fixture", "qubits", "shots_per_batch", "batches", "ordered_shots", "sha256"])
    for case in cases:
        traces = []
        for engine in engines:
            path = Path(tmp) / engine[0]
            run(engine, case, path)
            traces.append(path.read_bytes())
        if any(trace != traces[0] for trace in traces[1:]):
            raise ValueError(f"shot streams differ on {case}")
        total = case[2] * 16
        assert len(traces[0].splitlines()) == total
        out.writerow([*case, 16, total, hashlib.sha256(traces[0]).hexdigest()])

with (args.out / f"{report}-trials.csv").open("x") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow("trial fixture qubits method shots_per_batch batches max_bond state_bytes sampler_bytes evolution_ms prepare_ms first_ms next_15_ms peak_rss_bytes".split())
    for trial in range(7):
        for i, case in enumerate(cases):
            offset = (i + trial) % len(engines)
            for engine in engines[offset:] + engines[:offset]:
                out.writerow([trial + 1, *run(engine, case)])
                f.flush()
