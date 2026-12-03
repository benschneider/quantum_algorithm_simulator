"""Measure matched tree readout under the entropy suite's decimal 5 GB limit (macOS)."""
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
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--before", type=Path)
parser.add_argument("--after", type=Path)
parser.add_argument("--width", type=int, default=500)
parser.add_argument("--masks", type=int, nargs="+", default=[0, 1, 2])
parser.add_argument("--capacity-mask-dir", type=Path, help="use the capacity benchmark's mask-N.bin prefixes and shot seed 42")
parser.add_argument("--repeats", type=int, default=3)
parser.add_argument("--results", type=Path, default=HERE / "tree_trials.csv")
parser.add_argument("--evidence", type=Path, default=ROOT / "target/tree-evidence")
parser.add_argument("--family", nargs="+", choices=["tree", "star", "chain", "ring", "shared", "disjoint"], default=["tree", "star", "chain"])
parser.add_argument("--orders", nargs="+", choices=["natural", "shuffled"])
parser.add_argument("--shots", nargs="+", type=int, default=[1, 16, 256])
parser.add_argument("--measure-support", action="store_true", help="time the grouped minimum/stride query before amplitude lookup")
args = parser.parse_args()
assert args.before or args.after
assert 2 <= args.width <= 500 and args.repeats > 0
if args.measure_support and args.results == HERE / "tree_trials.csv":
    parser.error("--measure-support requires a separate --results file")
if "ring" in args.family and (args.width < 4 or args.width % 2):
    parser.error("alternating rings need even width of at least four")
if {"shared", "disjoint"}.intersection(args.family) and (args.width < 12 or args.width % 2):
    parser.error("alternating two-cycle fixtures need even width of at least twelve")
args.evidence.mkdir(parents=True, exist_ok=True)
proc = ctypes.CDLL("/usr/lib/libproc.dylib")
info = (ctypes.c_uint64 * 12)()
if args.capacity_mask_dir:
    if args.results == HERE / "tree_trials.csv":
        parser.error("--capacity-mask-dir requires a separate --results file")
    masks = {}
    required = (2 * args.width + 6) // 8
    for i in args.masks:
        with (args.capacity_mask_dir / f"mask-{i}.bin").open("rb") as source:
            prefix = source.read(required)
        if len(prefix) != required:
            parser.error(f"mask {i} has insufficient bits for width {args.width}")
        masks[i] = prefix.hex()
else:
    masks = {int(r["graph"]): r["mask_hex_lsb_first"] for r in csv.DictReader((HERE.parent / "cz-tableau-graphs.csv").open())}
fields = "build width family order generator_bits mask repeat shots shot_seed status route peak_rss_bytes gates circuit_heap_bytes state_heap_bytes peak_workload_heap_bytes author_ns evolve_ns lookup_ns sample_ns total_ns evidence_sha256".split()
if args.capacity_mask_dir:
    fields.append("mask_prefix_sha256")
    mask_digests = {i: hashlib.sha256(bytes.fromhex(prefix)).hexdigest() for i, prefix in masks.items()}
if args.measure_support:
    fields.extend(["support_ns", "first_hex", "stride_hex"])
identity = fields[:8]
def key(d):
    return tuple(str(d[f]) for f in identity)

def run(binary, params):
    with tempfile.TemporaryFile(mode="w+") as log:
        pid = os.posix_spawn(str(binary), [str(binary), *map(str,params)], dict(os.environ,RAYON_NUM_THREADS="1"),
                             file_actions=[(os.POSIX_SPAWN_DUP2,log.fileno(),1)])
        stopped = False
        while True:
            done, status, usage = os.wait4(pid, os.WNOHANG)
            if done:
                break
            if (not stopped and proc.proc_pidinfo(pid,4,0,info,ctypes.sizeof(info)) == ctypes.sizeof(info) and info[1] > CAP):
                os.kill(pid,signal.SIGKILL)
                stopped = True
            time.sleep(.005)
        log.seek(0)
        lines = [line.strip().split(",") for line in log]
    code = os.waitstatus_to_exitcode(status)
    status = "rss_watchdog" if stopped else {0:"fits",86:"heap_guard",87:"rss_guard"}.get(code)
    assert status, (params,code,usage.ru_maxrss,lines)
    if status == "fits" and usage.ru_maxrss > CAP:
        raise RuntimeError(f"successful worker exceeded cap: {usage.ru_maxrss}")
    stages = {line[0]:line[1:] for line in lines}
    gates,input_heap = stages["prepared"]
    result = dict(status=status, peak_rss_bytes=usage.ru_maxrss,gates=gates,circuit_heap_bytes=input_heap)
    if status == "fits":
        result.update(zip("route state_heap_bytes peak_workload_heap_bytes author_ns evolve_ns lookup_ns sample_ns total_ns".split(),stages["done"],strict=True))
        if args.measure_support and result["route"] == "grouped":
            result.update(zip(["first_hex", "stride_hex", "support_ns"], stages["support"], strict=True))
    else:
        assert "done" not in stages
        if "TREE_TRACE_STAGES" in os.environ:
            assert "evolved" not in stages, (params, stages)
    return result

existing = []
if args.results.exists() and args.results.stat().st_size:
    with args.results.open() as result_file:
        reader = csv.DictReader(result_file)
        if reader.fieldnames != fields:
            parser.error("existing results use a different CSV header")
        existing = list(reader)
    if args.capacity_mask_dir:
        for row in existing:
            i = int(row["mask"])
            if int(row["width"]) == args.width and i in masks and row["mask_prefix_sha256"] != mask_digests[i]:
                parser.error("mask prefix differs from recorded trials, choose a fresh CSV")
completed = {key(row) for row in existing}
# An allocator rejection in evolution precedes both queries and shot count.
# Record the measured failure once per circuit; never impute trial times.
failed = {key(row)[:6] for row in existing if row["status"] != "fits"}
envs = [(name,p.resolve()) for name,p in [("before",args.before),("after",args.after)] if p]
with args.results.open("a",buffering=1) as f:
    w=csv.DictWriter(f,fieldnames=fields,lineterminator="\n")
    if f.tell()==0:
        w.writeheader()
    for family in args.family:
        for order in (args.orders or (["natural","shuffled"] if family in ("tree", "ring", "shared", "disjoint") else ["natural"])):
            for k in ([0,args.width,2*args.width-1] if family=="tree" else [2*args.width-1]):
                for mask in (args.masks[:1] if k==0 else args.masks):
                    seed = 42 if args.capacity_mask_dir else 42 + mask
                    for rep in range(args.repeats):
                        for count in args.shots:
                            for build,binary in (envs if rep%2==0 else envs[::-1]):
                                row=dict(build=build,width=args.width,family=family,order=order,generator_bits=k,mask=mask,repeat=rep+1,shots=count,shot_seed=seed)
                                if args.capacity_mask_dir:
                                    row["mask_prefix_sha256"] = mask_digests[mask]
                                trial=key(row)
                                if trial in completed or trial[:6] in failed:
                                    continue
                                evidence=args.evidence/f"{build}-{args.width}-{family}-{order}-{k}-{mask}-{count}.txt"
                                old_hash=hashlib.sha256(evidence.read_bytes()).hexdigest() if evidence.exists() else None
                                params = [args.width,family,order,k,masks[mask][:2*((2*args.width+6)//8)],count,seed,evidence]
                                if args.measure_support:
                                    params.append("measure-support")
                                result=run(binary,params)
                                if result["status"]=="fits":
                                    digest=hashlib.sha256(evidence.read_bytes()).hexdigest()
                                    assert not old_hash or digest==old_hash
                                    result["evidence_sha256"]=digest
                                else:
                                    failed.add(trial[:6])
                                    print("guard:",trial,result["status"],result["peak_rss_bytes"],flush=True)
                                w.writerow(dict(row,**result))
