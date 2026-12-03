"""Run the leaf-only 100-qubit star from five through 99 terminal Hadamards on macOS."""
import argparse
import csv
import os
from pathlib import Path
import tempfile
from time import perf_counter_ns

HERE = Path(__file__).resolve().parent
CAP = 5_000_000_000
FIELDS = [
    "hadamards", "mask", "status", "peak_rss_bytes", "wall_ns", "gates",
    "retained_bytes", "peak_evolution_heap_bytes", "evolution_ns", "amplitude_probes",
    "exact_zeros", "max_nonzero_relative_error", "lookup_ns", "exact_ordered_shots",
    "sampling_ns",
]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--worker", required=True, type=Path, help="release leaf_sweep executable")
parser.add_argument("--committed-guard-worker", type=Path,
                    help="use the 0dfe215 entropy-budget worker for the 94 expected refusals")
parser.add_argument("--output", required=True, type=Path)
args = parser.parse_args()
with (HERE.parent / "cz-tableau-graphs.csv").open() as file:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(file)][:3]
assert len(masks) == 3 and all(len(m) * 4 >= 199 for m in masks)
with args.output.open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(FIELDS)
    for k in range(5, 100):
        refused = args.committed_guard_worker is not None and k > 5
        for trial, mask in enumerate(masks[:1] if refused else masks):
            if refused:
                exe = str(args.committed_guard_worker.resolve())
                command = [exe, "star-control", "99", "199", mask, str(CAP),
                           ",".join(map(str, range(1, k + 1)))]
            else:
                exe = str(args.worker.resolve())
                command = [exe, str(k), mask]
            with tempfile.TemporaryFile(mode="w+") as log:
                start = perf_counter_ns()
                pid = os.posix_spawn(exe, command, dict(os.environ, RAYON_NUM_THREADS="1"),
                                     file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
                _, status, usage = os.wait4(pid, 0)
                elapsed = perf_counter_ns() - start
                code = os.waitstatus_to_exitcode(status)
                assert code in ((86, 87) if refused else (0,)), (k, trial, code)
                assert usage.ru_maxrss <= CAP
                log.seek(0)
                result = log.read().strip().split(",") if code == 0 else [""] * (len(FIELDS) - 5)
                assert len(result) == len(FIELDS) - 5
                writer.writerow([k, trial, {0: "fits", 86: "heap_guard", 87: "rss_guard"}[code],
                                 usage.ru_maxrss, elapsed, *result])
                out.flush()
