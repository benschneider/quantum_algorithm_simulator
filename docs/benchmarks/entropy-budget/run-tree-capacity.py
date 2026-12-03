"""Run serialized 5 GB signed phase-graph capacity trials on macOS. Widths are qubit counts."""
import argparse
import csv
import ctypes
import hashlib
import os
from pathlib import Path
import signal
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BUDGET = 5_000_000_000
MASK_BYTES = 8_388_608  # Same source files as run-phase-capacity.py.
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("widths", type=int, nargs="+")
parser.add_argument("--family", choices=["tree", "shared"], default="tree")
parser.add_argument("--layouts", nargs="+", choices=["natural", "shuffled"], default=["natural", "shuffled"])
parser.add_argument("--masks", type=int, nargs="+", default=[0])
parser.add_argument("--mask-dir", type=Path, default=ROOT / "target/entropy-capacity-masks")
parser.add_argument("--executable", type=Path, default=ROOT / "target/release/tree_capacity")
parser.add_argument("--output", type=Path)
args = parser.parse_args()
if args.output is None:
    args.output = HERE / ("shared-cycle-capacity.csv" if args.family == "shared" else "tree-capacity.csv")
if sys.platform != "darwin" or any(n < 64 or 2*n-1 > MASK_BYTES*8 for n in args.widths):
    parser.error("macOS and widths between 64 and 33,554,432 are required")
if any(i < 0 for i in args.masks):
    parser.error("mask indices must be nonnegative")
if args.family == "shared" and any(n % 2 for n in args.widths):
    parser.error("shared-cycle circuits need even widths")
exe = str(args.executable.resolve(strict=True))
exe_hash = hashlib.sha256(Path(exe).read_bytes()).hexdigest()
args.mask_dir.mkdir(exist_ok=True, parents=True)

proc = ctypes.CDLL("/usr/lib/libproc.dylib")
info = (ctypes.c_uint64 * 12)()
metrics = {"authored": ["gates", "circuit_heap_bytes", "author_ns"],
           "evolved": ["state_heap_bytes", "evolve_ns"],
           "looked": ["lookup_ns", "representable_occupied", "underflow_occupied", "forbidden"],
           "sampled": ["sample_ns"], "done": ["peak_live_heap_bytes", "forced_bits_checked"]}
fields = ["width", "generator_bits", "order", "mask", "mask_sha256", "executable_sha256",
          "status", "last_stage", "peak_rss_bytes", "wall_ns"]
for columns in metrics.values():
    fields.extend(columns)
if args.family == "shared":
    fields.append("family")

def measure(n, layout, mask):
    env = dict(os.environ, RAYON_NUM_THREADS="1")
    with tempfile.TemporaryFile() as log:
        start = time.perf_counter_ns()
        command = [exe, str(n), layout, str(mask)]
        if args.family == "shared":
            command.extend(["--family", args.family])
        pid = os.posix_spawn(exe, command, env,
                             file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
        stopped = False
        last_report = start
        try:
            while True:
                done, status, usage = os.wait4(pid, os.WNOHANG)
                if done:
                    break
                if not stopped and proc.proc_pidinfo(pid, 4, 0, info, ctypes.sizeof(info)) == ctypes.sizeof(info):
                    if info[1] > BUDGET:
                        os.kill(pid, signal.SIGKILL)
                        stopped = True
                now = time.perf_counter_ns()
                if now - last_report >= 30_000_000_000:
                    progress = os.pread(log.fileno(), 8192, 0).decode().splitlines()
                    stage = next((v.split(",")[1] for v in reversed(progress) if v.startswith("stage,")), "startup")
                    print(f"{n} {layout} {mask.name} {stage} {(now-start)/1e9:.0f} s", flush=True)
                    last_report = now
                time.sleep(0.01)
        except BaseException:
            os.kill(pid, signal.SIGKILL)
            os.wait4(pid, 0)
            raise
        elapsed = time.perf_counter_ns() - start
        log.seek(0)
        lines = log.read().decode().splitlines()
    code = os.waitstatus_to_exitcode(status)
    status = "rss_watchdog" if stopped else {0: "fits", 86: "heap_guard", 87: "rss_guard"}.get(code)
    if status is None:
        raise RuntimeError((n, layout, code, lines))
    if status == "fits" and usage.ru_maxrss > BUDGET:
        status = "over_budget"
    result = dict(status=status, peak_rss_bytes=usage.ru_maxrss, wall_ns=elapsed)
    for line in lines:
        tag, *values = line.split(",")
        if tag == "stage":
            result["last_stage"], = values
        else:
            result.update(zip(metrics[tag], map(int,values), strict=True))
    if status == "fits":
        assert "forced_bits_checked" in result and sum(result[f] for f in metrics["looked"][1:]) == 64
        result["last_stage"] = "done"
    return result

existing = {}
if args.output.exists():
    with args.output.open() as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != fields:
            parser.error("output schema differs, choose a fresh CSV")
        for row in reader:
            if row.get("family", "tree") != args.family:
                parser.error("circuit family differs, choose a fresh CSV")
            if row["executable_sha256"] != exe_hash:
                parser.error("worker differs from recorded binary, choose a fresh CSV")
            existing[int(row["width"]),row["order"],int(row["mask"])] = row

masks = {}
for i in args.masks:
    path = args.mask_dir / f"mask-{i}.bin"
    if not path.exists():
        with path.open("xb") as f:
            f.write(os.urandom(MASK_BYTES))
    if path.stat().st_size != MASK_BYTES:
        parser.error(f"unexpected size for {path}")
    masks[i] = path, hashlib.sha256(path.read_bytes()).hexdigest()

with args.output.open("a",buffering=1) as out:
    writer = csv.DictWriter(out,fields,lineterminator="\n")
    if out.tell() == 0:
        writer.writeheader()
    for n in args.widths:
        for i,(path,digest) in masks.items():
            for layout in args.layouts:
                key = n,layout,i
                if key in existing:
                    if existing[key]["mask_sha256"] != digest:
                        parser.error("source mask changed, choose a fresh CSV")
                    continue
                result = measure(n,layout,path)
                if args.family == "shared":
                    result["family"] = args.family
                writer.writerow(dict(width=n,generator_bits=2*n-1,order=layout,mask=i,
                                     mask_sha256=digest,executable_sha256=exe_hash,**result))
                existing[key] = {"mask_sha256":digest}
                print(n, layout, i, result["status"], result["last_stage"],
                      f'{result["peak_rss_bytes"]/1e9:.3f} GB', f'{result["wall_ns"]/1e9:.2f} s',flush=True)
