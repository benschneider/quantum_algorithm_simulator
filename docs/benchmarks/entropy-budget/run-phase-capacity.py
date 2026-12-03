"""Run one fresh macOS process per (width, mask), appending measured results."""
import argparse
import csv
import ctypes
import hashlib
import os
from pathlib import Path
import signal
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CAP = 5_000_000_000
MAX_WIDTH = 8192
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("widths", type=int, nargs="+")
parser.add_argument("--masks", type=int, nargs="+", default=[0])
parser.add_argument("--mask-dir", type=Path, default=ROOT / "target/entropy-capacity-masks")
parser.add_argument("--output", type=Path, default=HERE / "phase-capacity.csv")
parser.add_argument("--executable", type=Path, default=ROOT / "target/release/examples/phase_capacity")
args = parser.parse_args()
assert all(32 <= n <= MAX_WIDTH for n in args.widths)
args.mask_dir.mkdir(exist_ok=True, parents=True)
exe = str(args.executable.resolve())
proc = ctypes.CDLL("/usr/lib/libproc.dylib")
info = (ctypes.c_uint64 * 12)()  # proc_taskinfo, pti_resident_size at byte 8

def run(width, path):
    with tempfile.TemporaryFile(mode="w+") as log:
        pid = os.posix_spawn(exe, [exe, str(width), str(path)], dict(os.environ, RAYON_NUM_THREADS="1"),
                             file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
        stopped = False
        while True:
            done, status, usage = os.wait4(pid, os.WNOHANG)
            if done:
                break
            if (not stopped and proc.proc_pidinfo(pid, 4, 0, info, ctypes.sizeof(info)) == ctypes.sizeof(info)
                    and info[1] > CAP):
                os.kill(pid, signal.SIGKILL)
                stopped = True
            time.sleep(0.02)
        log.seek(0)
        stages = [line.strip().split(",") for line in log]
    code = os.waitstatus_to_exitcode(status)
    if stopped:
        result = "rss_watchdog"
    elif code == 0:
        result = "fits" if usage.ru_maxrss <= CAP else "over_budget"
    else:
        result = {86: "heap_guard", 87: "rss_guard"}[code]
    stage = stages[-1][0]
    gates, input_heap = next((s[1:] for s in stages if s[0] == "evolving"), ["", ""])
    metrics = stages[-1][1:] if stage == "done" else ["", "", ""]
    return [result, stage, usage.ru_maxrss, gates, input_heap, *metrics]

completed = {}
if args.output.exists():
    with args.output.open() as existing:
        for row in csv.DictReader(existing):
            completed[int(row["width"]), int(row["mask"])] = row["mask_file_sha256"]

with args.output.open("a", buffering=1) as f:
    writer = csv.writer(f, lineterminator="\n")
    if f.tell() == 0:
        writer.writerow(["width","generator_bits","mask","mask_file_sha256","status","last_stage","peak_rss_bytes",
                         "gates","input_live_heap_bytes","evolution_ns","peak_live_heap_bytes","forced_shots_checked"])
    for i in args.masks:
        path = args.mask_dir / f"mask-{i}.bin"
        if not path.exists():
            with path.open("xb") as mask:
                mask.write(os.urandom(MAX_WIDTH**2 // 8))
        assert path.stat().st_size == MAX_WIDTH**2 // 8
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        for n in args.widths:
            previous = completed.get((n, i))
            if previous is not None:
                if previous != digest:
                    parser.error("saved results use different masks; choose a fresh --output")
                continue
            row = run(n, path)
            writer.writerow([n, n*n, i, digest, *row])
            print(n, i, row[0], row[1], round(row[2]/1e9, 3), flush=True)
