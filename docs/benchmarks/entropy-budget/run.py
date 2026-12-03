"""Replay the saved 100-wire graph, chain and star ensembles on macOS."""
import csv
from pathlib import Path
import os
import tempfile

HERE = Path(__file__).resolve().parent
EXE = str(HERE.parents[2] / "target/release/entropy-budget")
ENV = dict(os.environ, RAYON_NUM_THREADS="1")
with (HERE.parent / "cz-tableau-graphs.csv").open() as file:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(file)]
assert len(masks) == 12

def original_points():
    for k in [0, 50, 100, 116, 132, 140, 144, 148, 152, 160, 180, 199, 512, 1024, 2500, 5050]:
        for family in ["graph-cz", "graph-hcxh"]:
            yield family, 4950, k
    for edges in [0, 4, 8, 12, 16, 18, 20, 21, 22, 23, 30, 64, 99]:
        yield "chain", edges, 100 + edges
        if edges <= 23:
            yield "star", edges, 100 + edges
    for edges in [22, 23]:
        yield "star", edges, 0

def run(family, edges, k, mask, budget):
    args = [EXE, family, str(edges), str(k), mask, str(budget)]
    with tempfile.TemporaryFile() as log:
        pid = os.posix_spawn(EXE, args, ENV, file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
        _, status, usage = os.wait4(pid, 0)
        code = os.waitstatus_to_exitcode(status)
        if code not in (0, 86, 87):
            raise RuntimeError((family, edges, k, code))
        log.seek(0)
        fields = log.read().decode().strip().split(",") if code == 0 else [""] * 6
    status = {0: "fits", 86: "heap_guard", 87: "rss_guard"}[code]
    if code == 0 and usage.ru_maxrss > budget:
        status = "over_budget"
    assert len(fields) == 6
    return [status, usage.ru_maxrss, *fields]

with (HERE / "trials.csv").open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["budget_bytes", "sweep", "family", "edge_slots", "entropy_bits", "trial",
                     "status", "peak_rss_bytes", "route", "gates", "state_bytes",
                     "peak_evolution_heap_bytes", "amplitude_relative_error", "evolution_ns"])
    for budget in [250_000_000, 5_000_000_000]:
        cases = [("original", *point) for point in original_points()]
        if budget == 5_000_000_000:
            for edges in range(24, 28):
                cases.append(("extension", "star", edges, 100 + edges))
                cases.append(("extension", "chain", edges, 100 + edges))
            cases += [("extension", "star", edges, 0) for edges in (26, 27)]
        for sweep, family, edges, k in cases:
            for i, mask in enumerate(masks if k else masks[:1]):
                writer.writerow([budget, sweep, family, edges, k, i, *run(family, edges, k, mask, budget)])
                out.flush()
