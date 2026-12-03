"""Run on macOS from the repository root after building the release worker."""
import csv
import os
from pathlib import Path
import random
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
EXE = str(HERE.parents[2] / "target/release/gate-dominance")
GATES = subprocess.check_output([EXE, "list"], text=True).split()
POWER = {"XPow", "YPow", "ZPow", "CXPow", "CYPow", "CZPow", "CCZPow"}
FIXED_CONTROLS = {"SqrtX", "SqrtY", "CX", "CZ", "CY", "SWAP", "MOVE", "Custom", "CCNOT", "SYC"}
CASES = [(g, "standard", "direct") for g in GATES]
CASES += [(g, "standard", "expanded") for g in sorted(FIXED_CONTROLS)]
CASES += [(g, "alias", spelling) for g in sorted(POWER) for spelling in ("direct", "expanded")]
SEEDS = (53, 103, 197, 311, 509)
ENV = dict(os.environ, RAYON_NUM_THREADS="1")

with (HERE / "trials.csv").open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["gate", "parameter_set", "encoding", "qubits", "block", "seed",
                     "status", "peak_rss_bytes", "authored_gates", "route", "evolution_ns",
                     "retained_heap_bytes", "peak_evolution_heap_bytes", "dense_max_error",
                     "equivalent_dense_max_error"])
    for n, block in [(10, 10), (100, 10), (100, 100)]:
        for seed in SEEDS:
            cases = CASES.copy()
            random.Random(seed).shuffle(cases)
            for gate, mode, encoding in cases:
                args = [EXE, gate, mode, str(n), str(block), str(seed), encoding]
                with tempfile.TemporaryFile() as log:
                    pid = os.posix_spawn(EXE, args, ENV, file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
                    _, status, usage = os.wait4(pid, 0)
                    code = os.waitstatus_to_exitcode(status)
                    if code not in (0, 86, 87):
                        raise RuntimeError((args[1:], code))
                    log.seek(0)
                    fields = log.read().decode().strip().split(",") if code == 0 else [""] * 7
                status = {0: "complete", 86: "heap_guard", 87: "rss_guard"}[code]
                if fields[1] == "unsupported":
                    status = "unsupported"
                if code == 0 and usage.ru_maxrss > 250_000_000:
                    status = "over_budget"
                writer.writerow([gate, mode, encoding, n, block, seed, status, usage.ru_maxrss, *fields])
                out.flush()
