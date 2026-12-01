"""Run from the repository root with the path to a release qdd_depth executable."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

exe = Path(sys.argv[1]).resolve()
out = Path(__file__).resolve().parent
env = dict(os.environ, RAYON_NUM_THREADS="1")
fields = "family wires rounds gates trial engine evolution_ns peak_heap_bytes retained_heap_bytes final_structure".split()
if sys.argv[2:] == ["crossing"]:
    prefix = "qdd-crossing"
    cases = [(20, "crossing", range(1, 10)), (20, "keep-pairs", (1, 3, 5, 7, 9))]
    cases += [(24, family, (5, 7)) for family in ("crossing", "keep-pairs")]
    cases += [(64, "cross-blocks", (1, 3, 5, 7))]
elif not sys.argv[2:]:
    prefix = "qdd-depth"
    cases = [(n, family, (1, 2, 4, 8)) for n, family in
             [(10, "chain"), (22, "chain"), (64, "pairs"), (64, "blocks8"), (64, "blocks16")]]
else:
    raise SystemExit("usage: qdd-depth.py RELEASE_EXECUTABLE [crossing]")
checks = []
with (out / f"{prefix}.csv").open("w") as f:
    writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    for wires, family, depths in cases:
        for rounds in depths:
            case = [family, str(wires), str(rounds)]
            check = subprocess.check_output([exe, "check", *case], env=env, text=True)
            checks.append(dict(family=family, wires=wires, rounds=rounds, checks=json.loads(check)))
            (out / f"{prefix}-checks.json").write_text(json.dumps(checks, indent=2) + "\n")
            engines = ["qdd", "mps", "grouped"]
            for trial in range(3):
                for engine in engines[trial:] + engines[:trial]:
                    values = subprocess.check_output([exe, engine, *case], env=env, text=True).strip().split(",")
                    gates, ns, peak, retained, structure = map(int, values)
                    writer.writerow(dict(family=family, wires=wires, rounds=rounds, gates=gates, trial=trial, engine=engine,
                                         evolution_ns=ns, peak_heap_bytes=peak, retained_heap_bytes=retained,
                                         final_structure=structure))
                f.flush()
            print(f"{family} {wires} wires {rounds} rounds measured and verified", flush=True)
