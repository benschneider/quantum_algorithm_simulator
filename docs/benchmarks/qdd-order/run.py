"""Run on macOS with the release qdd-order worker in the repository target directory."""
import argparse
import csv
import os
import random
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXE = str(HERE.parents[2] / "target/release/qdd-order")
with (HERE.parent / "cz-tableau-graphs.csv").open() as f:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(f)]
modes = ["authored", "degree", "auto", "frontier", "production"]
families = ["star-low", "star-high", "star-shuffled", "two-hub",
            "chain", "chain-shuffled", "random-tree", "random-graph"]
env = dict(os.environ, RAYON_NUM_THREADS="1")

def launch(args):
    with tempfile.TemporaryFile() as f:
        pid=os.posix_spawn(EXE, [EXE, *args], env, file_actions=[(os.POSIX_SPAWN_DUP2, f.fileno(), 1)])
        _, status, usage=os.wait4(pid,0)
        code=os.waitstatus_to_exitcode(status)
        if code in (86,87):
            return ["heap_guard" if code==86 else "rss_guard", "", "", "", ""],usage.ru_maxrss
        if code:
            raise RuntimeError((args[:3],args[4:],code))
        f.seek(0)
        return f.read().decode().strip().split(","),usage.ru_maxrss

parser = argparse.ArgumentParser()
parser.add_argument("--refinement", action="store_true", help="compare structural orders on the original and held-out seeds")
opts = parser.parse_args()
seeds = [53, 103, 197, 311, 509]
if opts.refinement:
    modes = ["frontier", "refined", "combined", "forest"]
    seeds += [601, 701, 809, 907, 1009]
output = "refinement-trials.csv" if opts.refinement else "trials.csv"
with (HERE/output).open("w") as out:
    w=csv.writer(out,lineterminator="\n")
    w.writerow(["wires","layout","last_gate","seed","mask","method","status","order_or_solver",
                "prefix_ns","total_ns","reachable_nodes","process_peak_rss_bytes","amplitudes_checked",
                "max_scaled_error","ordered_shots_matching_production_out_of_768","logical_shot_digest"]
               + (["peak_reachable_nodes", "interactions_applied"] if opts.refinement else []))
    for n in (12,100):
        for i,seed in enumerate(seeds):
            cases=[(family, step, mode) for family in families for mode in modes
                   for step in (["diag","h"] if family in ("star-low","two-hub","random-graph") else ["diag"])]
            random.Random(seed).shuffle(cases)
            for family,step,mode in cases:
                args=[family,str(n),str(seed),masks[i],mode,step]
                timed,rss=launch([*args,"time"])
                checks=[""]*4
                if timed[0]=="ok" and mode!="production":
                    checked,_=launch([*args,"verify"])
                    assert checked[:2]==timed[:2] and checked[4]==timed[4]
                    checks=checked[5:]
                    assert len(checks)==4
                    if n>16:checks[2]=""
                extra = []
                if opts.refinement:
                    counted, _ = launch([*args, "nodes"])
                    assert counted[:2] == timed[:2]
                    extra = counted[2:]
                    assert len(extra) == 2
                w.writerow([n,family,step,seed,i,mode,*timed,rss,*checks,*extra]);out.flush()
