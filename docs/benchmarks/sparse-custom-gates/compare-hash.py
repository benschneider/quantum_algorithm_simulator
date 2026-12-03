"""Compare repeated custom-gate kernels in separate release processes."""
import csv
import itertools
import os
from pathlib import Path
import subprocess
import sys

binary = Path(sys.argv[1]).resolve()
output = Path(sys.argv[2])
modes = ("production", "rows", "hash")
headers = ("width", "applications", "trial", "method", "build_ms", "conversion_ms",
           "apply_ms", "total_ms", "operator_bytes", "peak_rss_bytes")
if sys.platform != "darwin" and not sys.platform.startswith("linux"):
    raise SystemExit("RSS units are defined for Darwin and Linux")
rss_scale = 1 if sys.platform == "darwin" else 1024
with output.open("w", newline="") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(headers)
    for width in (12, 18):
        subprocess.run([binary, "check", str(width), "64"], check=True)
        for reps in (1, 16, 64):
            for trial, order in enumerate(itertools.permutations(modes), 1):
                for mode in order:
                    with subprocess.Popen([binary, mode, str(width), str(reps)],
                                          stdout=subprocess.PIPE, text=True) as child:
                        values = child.stdout.read().strip().split(",")
                        _, status, usage = os.wait4(child.pid, 0)
                        child.returncode = os.waitstatus_to_exitcode(status)
                        if child.returncode:
                            raise RuntimeError((mode, width, reps, child.returncode))
                    writer.writerow([width, reps, trial, mode, *values, usage.ru_maxrss * rss_scale])
