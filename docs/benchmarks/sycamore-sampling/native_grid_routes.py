"""Run the native_grid_routes release example with independent process guards (POSIX)."""

import argparse
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryFile
from time import monotonic, sleep

import psutil


def measure(executable, edit, order, query):
    # wait4 also records the true peak for workers faster than the sampling interval.
    with (
        TemporaryFile(mode="w+") as output,
        subprocess.Popen(
            [executable, edit, order, query],
            stdout=output,
            env={**os.environ, "RAYON_NUM_THREADS": "1"},
        ) as worker,
    ):
        start = monotonic()
        proc = psutil.Process(worker.pid)
        stopped = None
        while True:
            pid, status, usage = os.wait4(worker.pid, os.WNOHANG)
            if pid:
                break
            try:
                if proc.memory_info().rss > 1 << 30:
                    stopped = "external RSS guard"
                elif monotonic() - start > 45:
                    stopped = "external time guard"
            except psutil.NoSuchProcess:
                continue
            if stopped:
                worker.kill()
                _, status, usage = os.wait4(worker.pid, 0)
                break
            sleep(0.002)
        worker.returncode = os.waitstatus_to_exitcode(status)
        if stopped:
            row = dict(edit=edit, order=order, query=query, stopped=stopped)
        elif worker.returncode:
            raise RuntimeError(f"{edit}/{order}/{query} exited {worker.returncode}")
        else:
            output.seek(0)
            row = json.load(output)
        row["peak_rss_bytes"] = usage.ru_maxrss * (
            1 if sys.platform == "darwin" else 1024
        )
        return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("example", type=Path)
    args = parser.parse_args()
    edits = ("base", "angle", "czpow", "diagonal-fsim", "fsim", "far-fsim")
    cases = product(
        edits, ("logical", "shuffled"), ("compact", "batch", "compact256", "full")
    )
    print(
        json.dumps([measure(args.example.resolve(), *case) for case in cases], indent=2)
    )
