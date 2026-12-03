"""Replay every signed star/chain at 5 GB plus three larger stars, on macOS."""
import csv
import os
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXE = str(HERE.parents[2] / "target/release/qdd-order")
BUDGET = 5_000_000_000
assert sys.platform == "darwin", "This peak RSS counter uses bytes on macOS."
with (HERE.parent / "cz-tableau-graphs.csv").open() as f:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(f)]
with (HERE / "trials.csv").open() as f:
    jobs = [(r["family"], int(r["edge_slots"]), int(r["entropy_bits"]), int(r["trial"]))
            for r in csv.DictReader(f)
            if int(r["budget_bytes"]) == BUDGET and r["family"] in ("chain", "star")]
for edges in (30, 64, 99):
    jobs.extend(("star", edges, 100 + edges, i) for i in range(len(masks)))
assert len(set(jobs)) == len(jobs)
env = dict(os.environ, RAYON_NUM_THREADS="1")
with (HERE / "qdd-5gb.csv").open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["budget_bytes", "family", "edge_slots", "entropy_bits", "trial", "status",
                     "peak_rss_bytes", "wire_order", "gates", "state_bytes", "peak_evolution_heap_bytes",
                     "amplitude_relative_error", "evolution_ns", "reachable_nodes"])
    for family, edges, entropy, trial in jobs:
        mask = masks[trial]
        args = [EXE, "entropy", family, str(edges), str(entropy), mask, str(BUDGET)]
        with tempfile.TemporaryFile() as f:
            pid = os.posix_spawn(EXE, args, env, file_actions=[(os.POSIX_SPAWN_DUP2, f.fileno(), 1)])
            _, status, usage = os.wait4(pid, 0)
            code = os.waitstatus_to_exitcode(status)
            if code not in (0, 86, 87):
                raise RuntimeError((family, edges, trial, code))
            f.seek(0)
            fields = f.read().decode().strip().split(",") if code == 0 else [""] * 7
        status = {0: "fits", 86: "heap_guard", 87: "rss_guard"}[code]
        if code == 0:
            assert len(fields) == 7
            if usage.ru_maxrss > BUDGET:
                status = "over_budget"
            input_signs = int.from_bytes(bytes.fromhex(mask), "little") & ((1 << min(entropy, 100)) - 1)
            assert int(fields[1]) == 100 + input_signs.bit_count() + edges
        writer.writerow([BUDGET, family, edges, entropy, trial, status, usage.ru_maxrss, *fields])
