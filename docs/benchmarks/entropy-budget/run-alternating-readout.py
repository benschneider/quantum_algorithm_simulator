"""Run matched native readout trials, each in a fresh guarded macOS process."""
import argparse
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--worker", type=Path, default=HERE.parents[2] / "target/release/alternating_readout")
parser.add_argument("--baseline-worker", type=Path, help="compare automatic builds in MPS draw order and standalone readouts")
parser.add_argument("--output", type=Path)
parser.add_argument("--widths", nargs="+", type=int, default=[10, 16, 20, 24, 26, 28, 50, 100])
parser.add_argument("--repeats", type=int, default=3)
parser.add_argument("--compare-readouts", action="store_true", help="compare two automatic workers using the same two-weight MPS route")
parser.add_argument("--shots-per-seed", type=int, default=256)
args = parser.parse_args()
assert args.shots_per_seed > 0
sample_count = 3 * args.shots_per_seed
if (args.compare_readouts or args.shots_per_seed != 256) and args.output is None:
    parser.error("--output is required for a custom comparison")
if args.compare_readouts and not args.baseline_worker:
    parser.error("--compare-readouts requires --baseline-worker")
assert sys.platform == "darwin" and args.repeats > 0
exe = str(args.worker.resolve())
baseline = str(args.baseline_worker.resolve()) if args.baseline_worker else None
output = args.output or HERE / ("alternating-readout-production.csv" if baseline else "alternating-readout.csv")
environment = dict(os.environ, RAYON_NUM_THREADS="1")
identity_column = f"identical_to_baseline_of_{sample_count}" if baseline else f"identical_to_auto_of_{sample_count}"
columns = ["width", "circuit_seed", "repeat", "method", "status", "peak_rss_bytes",
           "route", "protocol", "gates", "author_ns", "prepare_ns", "lookup64_ns",
           f"sample{sample_count}_ns", "end_to_end_ns", "zero_probes", "zeros_exact",
           "max_zero_abs", "max_occupied_relative", f"ordered_matches_of_{sample_count}",
           identity_column, "peak_workload_heap_bytes"]

def measure(n, seed, method, protocol, path):
    binary = baseline if method == "baseline" else exe
    command = [binary, "auto" if method == "baseline" else method, str(n), str(seed), protocol, str(path)]
    if args.shots_per_seed != 256:
        command.append(str(args.shots_per_seed))
    with tempfile.TemporaryFile(mode="w+") as f:
        pid = os.posix_spawn(binary, command, environment,
                             file_actions=[(os.POSIX_SPAWN_DUP2, f.fileno(), 1)])
        _, status, usage = os.wait4(pid, 0)
        code = os.waitstatus_to_exitcode(status)
        rss = usage.ru_maxrss
        assert rss <= 5_000_000_000
        common = dict(method=method, peak_rss_bytes=rss)
        if code in (86, 87):
            assert not baseline and method == "auto"
            return dict(common, status={86:"heap_guard", 87:"rss_guard"}[code])
        assert code == 0, command
        f.seek(0)
        route, *times = f.read().strip().split(",")
        heap_bytes = int(times.pop())
        assert len(times) == 6 and sum(map(int, times[1:5])) == int(times[5])
        actual_protocol = ("mps" if route in ("mps", "mps-two-weight") else "grouped") if method in ("auto", "baseline") else protocol
        if baseline:
            assert route == {"auto":"mps-two-weight", "baseline":"mps-two-weight" if args.compare_readouts else "mps", "two-weight":"two-weight"}[method], (method,route)
        assert path.stat().st_size == (64+sample_count)*16
        return dict(common, status="fits",route=route,protocol=actual_protocol,
                    peak_workload_heap_bytes=heap_bytes, **dict(zip(columns[8:14],times)))

def verify(n, seed, row, path):
    result = subprocess.check_output([exe, "check", str(n), str(seed), row["protocol"], path, str(args.shots_per_seed)],
                                     env=environment, text=True).strip().split(",")
    assert len(result)==5
    zero_count, exact_zeros, zero_abs, nonzero_rel, matched = result
    assert 0 < int(zero_count) < 64 and int(matched) == sample_count, (n,seed,row["route"],result)
    assert float(zero_abs) < 1e-12 and float(nonzero_rel) < 1e-10, (n,seed,result)
    if row["method"] == "two-weight" or row["route"] == "mps-two-weight":
        assert exact_zeros == zero_count
    return dict(zip(columns[14:19],result))

with tempfile.TemporaryDirectory() as tmp, output.open("w") as f:
    work = Path(tmp)
    writer = csv.DictWriter(f,fieldnames=columns,lineterminator="\n")
    writer.writeheader()
    for n in args.widths:
        for seed in (17,53,119):
            if baseline:
                protocol = "mps"
                modes = [("baseline",protocol),("auto",protocol),("two-weight",protocol),("two-weight","grouped")]
                if args.compare_readouts:
                    modes = modes[:2]
                comparison = "baseline"
            else:
                pilot = measure(n,seed,"auto","grouped",work/"pilot")
                protocol = pilot.get("protocol","grouped")
                modes = [("auto",protocol),("two-weight",protocol)]
                if protocol == "mps":
                    modes.append(("two-weight","grouped"))
                comparison = "auto"
            previous = {}
            for rep in range(args.repeats):
                rows = []
                shots = {}
                for method, draw in modes[rep % len(modes):] + modes[:rep % len(modes)]:
                    path = work/f"{method}-{draw}"
                    row = measure(n,seed,method,draw,path)
                    if row["status"] == "fits":
                        data = path.read_bytes()
                        key = method,draw
                        if args.compare_readouts:
                            peer = previous.get(("auto" if method == "baseline" else "baseline", draw))
                            if peer is not None:
                                assert data == peer[0], (n, seed, rep, method)
                        if key not in previous or previous[key][0] != data:
                            previous[key] = data,verify(n,seed,row,path)
                        row.update(previous[key][1])
                        shots[key] = data[64*16:]
                    rows.append(row)
                for row in rows:
                    if (comparison,protocol) in shots and row.get("protocol")==protocol:
                        a=shots[comparison,protocol]
                        b=shots[row["method"],protocol]
                        row[identity_column]=sum(a[p:p+16]==b[p:p+16] for p in range(0,len(a),16))
                        if baseline:
                            assert row[identity_column] == sample_count, (n,seed,rep)
                    writer.writerow(dict(row,width=n,circuit_seed=seed,repeat=rep+1))
                f.flush()
