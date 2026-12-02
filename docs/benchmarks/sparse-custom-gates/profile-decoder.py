"""Profile the mix4 matrix decoder on macOS with two builds of sparse_gate_load."""
import argparse
import csv
import filecmp
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def decode(exe, fixture):
    with tempfile.TemporaryFile(mode="w+") as out, tempfile.TemporaryFile(mode="w+") as err:
        with subprocess.Popen([exe, "decode", fixture], stdout=out, stderr=err) as child:
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
        err.seek(0)
        log = err.read()
        if child.returncode:
            raise RuntimeError(log or f"decoder exited with {child.returncode}")
        out.seek(0)
        ms = float(next(line.removeprefix("decode_ms=") for line in out if line.startswith("decode_ms=")))
    return ms, usage.ru_maxrss, list(csv.reader(log.splitlines()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("production", type=Path)
    parser.add_argument("profiled", type=Path)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--work", type=Path, default=Path("target/matrix-decode-profile/results"))
    args = parser.parse_args()
    if sys.platform != "darwin":
        parser.error("the memory probes and peak RSS units in this profile are macOS-specific")
    work = args.work
    work.mkdir(exist_ok=True, parents=True)
    builds = [("production", args.production.resolve()), ("profiled", args.profiled.resolve())]
    stages = ["entry", "content", "column_major", "rows", "drop_content", "matrix"]
    with (work / "decode-totals.csv").open("w") as totals, (work / "decode-stages.csv").open("w") as events:
        timing = csv.writer(totals, lineterminator="\n")
        samples = csv.writer(events, lineterminator="\n")
        timing.writerow(["trial", "build", "decode_ms", "peak_rss_bytes"])
        samples.writerow(["trial", "stage", "stage_ms", "malloc_in_use_bytes", "rss_bytes", "peak_rss_bytes"])
        for trial in range(8):
            for name, exe in builds if trial % 2 == 0 else reversed(builds):
                ms, peak, records = decode(exe, args.fixture)
                timing.writerow([trial, name, ms, peak])
                rows = [r[1:] for r in records if r and r[0] == "decoder_stage"]
                assert [r[0] for r in rows] == (stages if name == "profiled" else [])
                for r in rows:
                    samples.writerow([trial, *r])
            totals.flush()
            events.flush()
    for name, exe in builds:
        subprocess.run([exe, "load", args.fixture, work / name], check=True)
    assert (work / "production").stat().st_size == 8192 * 8
    assert filecmp.cmp(work / "production", work / "profiled", shallow=False)


if __name__ == "__main__":
    main()
