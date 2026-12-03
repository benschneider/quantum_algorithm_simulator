"""Time the built-in and explicit-matrix controls in fresh macOS processes."""
import argparse
import csv
import os
from pathlib import Path
import tempfile

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--before", type=Path, required=True)
parser.add_argument("--after", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
parser.add_argument("--repeats", type=int, default=12)
args = parser.parse_args()
if args.repeats < 1:
    parser.error("positive repeat count required")

builds = [("before", str(args.before.resolve())), ("after", str(args.after.resolve()))]
environment = dict(os.environ, RAYON_NUM_THREADS="1")
with args.output.open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(["mode", "repetition", "build", "authored_heap_bytes",
                     "peak_heap_bytes", "peak_rss_bytes", "author_ns", "total_ns"])
    for rep in range(args.repeats):
        for mode in ("builtin", "dense", "sparse"):
            for build, exe in (builds if rep % 2 == 0 else reversed(builds)):
                with tempfile.TemporaryFile(mode="w+") as log:
                    redirect = [(os.POSIX_SPAWN_DUP2, log.fileno(), 1)]
                    pid = os.posix_spawn(exe, [exe, mode], environment, file_actions=redirect)
                    _, status, usage = os.wait4(pid, 0)
                    if os.waitstatus_to_exitcode(status):
                        raise RuntimeError((mode, build, rep, status))
                    log.seek(0)
                    retained, peak, author, runtime = map(int, log.read().strip().split(","))
                    writer.writerow([mode, rep + 1, build, retained, peak, usage.ru_maxrss, author, runtime])
