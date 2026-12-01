"""Compare two release builds of the sparse_gate_load example, one process per measurement."""
import argparse
import csv
import filecmp
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def measure(command):
    with tempfile.TemporaryFile(mode="w+") as output:
        with subprocess.Popen(command, stdout=output) as child:
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
            if child.returncode:
                raise subprocess.CalledProcessError(child.returncode, command)
        output.seek(0)
        fields = dict(line.strip().split("=", 1) for line in output if "=" in line)
    rss_bytes = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    return fields, rss_bytes / 2**20


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("direct", type=Path)
    parser.add_argument("--work", type=Path, default=Path("target/sparse-gate-load/results"))
    parser.add_argument("--trials", type=int, default=5)
    args = parser.parse_args()
    work = args.work
    work.mkdir(parents=True, exist_ok=True)
    builds = [("baseline", args.baseline.resolve()), ("direct", args.direct.resolve())]
    with (work / "trials.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["gate_qubits", "family", "mode", "trial", "build", "convert_ms",
                         "decode_ms", "run_ms", "peak_rss_mib"])
        for width in (10, 11, 12):
            for family in ("perm", "mix4"):
                modes = ["convert", "load"]
                fixture = work / "gate.json"
                subprocess.run([builds[0][1], "generate", fixture, str(width), family], check=True)
                if width == 12:
                    modes.append("decode")
                for mode in modes:
                    for trial in range(args.trials):
                        order = builds if trial % 2 == 0 else reversed(builds)
                        for name, exe in order:
                            out = work / name
                            if mode == "convert":
                                command = [exe, mode, str(width), family, out]
                            elif mode == "load":
                                command = [exe, mode, fixture, out]
                            else:
                                command = [exe, mode, fixture]
                            data, rss = measure(command)
                            keys = {"convert": ["convert_ms"], "load": ["decode_ms", "run_ms"],
                                    "decode": ["decode_ms"]}[mode]
                            for key in keys:
                                assert float(data[key]) >= 0
                            writer.writerow([width, family, mode, trial, name, data.get("convert_ms", ""),
                                             data.get("decode_ms", ""), data.get("run_ms", ""), f"{rss:.3f}"])
                        if mode != "decode":
                            dim = 1 << width
                            nnz = dim * (1 if family == "perm" else 4)
                            expected_bytes = 16 * dim if mode == "load" else 8 * (dim + 1) + 16 * nnz
                            assert (work / "baseline").stat().st_size == expected_bytes
                            assert filecmp.cmp(work / "baseline", work / "direct", shallow=False), (width, family, mode)
                    f.flush()
                    print(width, family, mode, "complete", flush=True)


if __name__ == "__main__":
    main()
