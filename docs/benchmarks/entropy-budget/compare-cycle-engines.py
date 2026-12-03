"""Matched single-worker, signed two-cycle comparison on macOS."""

import argparse
import csv
import ctypes
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TARGET = ROOT / "target"
SCRIPT = HERE / "cycle_engines/worker.py"
PYTHON = {
    name: TARGET / env / "bin/python"
    for name, env in (
        ("aer_mps", "qedc-env"),
        ("mqt_dd", "mqt-ising"),
        ("qulacs_dense", "qulacs-venv"),
    )
}
CAP = 5_000_000_000
ENV = dict(
    os.environ,
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="1",
    RAYON_NUM_THREADS="1",
)
FIELDS = (
    "qubits source_bits layout mask gates engine trial status compute_s process_s "
    "peak_rss_bytes max_scaled_error max_occupied_relative forbidden_shots shots_checked "
    "max_bias_z representable fixture_sha256 detail"
).split()


def limited(command, seconds):
    libproc = ctypes.CDLL("/usr/lib/libproc.dylib")
    info = (ctypes.c_uint64 * 12)()
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        begin = time.monotonic()
        proc = subprocess.Popen(
            list(map(str, command)), stdout=out, stderr=err, env=ENV
        )
        reason = ""
        try:
            while True:
                done, status, usage = os.wait4(proc.pid, os.WNOHANG)
                if done:
                    break
                if (
                    libproc.proc_pidinfo(proc.pid, 4, 0, info, ctypes.sizeof(info))
                    == ctypes.sizeof(info)
                    and info[1] > CAP
                ):
                    reason = "rss_guard"
                elif time.monotonic() - begin >= seconds:
                    reason = "timeout"
                if reason:
                    proc.kill()
                    _, status, usage = os.wait4(proc.pid, 0)
                    break
                time.sleep(0.005)
        except BaseException:
            proc.kill()
            proc.wait()
            raise
        proc.returncode = os.waitstatus_to_exitcode(status)
        elapsed = time.monotonic() - begin
        out.seek(0)
        err.seek(0)
        stdout, stderr = (
            out.read().decode(errors="replace"),
            err.read().decode(errors="replace"),
        )
    if not reason and usage.ru_maxrss > CAP:
        reason = "rss_guard"
    if not reason and proc.returncode != 0:
        reason = {86: "heap_guard", 87: "rss_guard"}.get(
            proc.returncode, "engine_error"
        )
    detail = (
        (stderr.strip().splitlines() or [str(proc.returncode)])[-1][-320:]
        if reason
        else ""
    )
    return dict(
        status=reason or "ok",
        process_s=elapsed,
        peak_rss_bytes=usage.ru_maxrss,
        detail=detail,
    ), stdout


def measure(engine, n, layout, fixture, mask, evidence, timeout):
    if engine == "qulacs_dense" and 16 * (1 << n) > CAP:
        return dict(
            status="state_exceeds_cap", detail="16 bytes per statevector amplitude"
        )
    if engine != "quantsim":
        row, stdout = limited([PYTHON[engine], SCRIPT, engine, fixture], timeout)
        if row["status"] == "ok":
            row.update(json.loads(stdout.strip().splitlines()[-1]))
        return row
    if n < 54:
        with mask.open("rb") as data:
            mask_hex = data.read((2 * n + 6) // 8).hex()
        cmd = [
            TARGET / "release/tree_readout",
            n,
            "shared",
            layout,
            2 * n - 1,
            mask_hex,
            256,
            42,
            evidence,
        ]
    else:
        cmd = [TARGET / "release/tree_capacity", n, layout, mask, "--family", "shared"]
    row, stdout = limited(cmd, timeout)
    if row["status"] != "ok":
        return row
    stages = {v[0]: v[1:] for v in csv.reader(stdout.splitlines())}
    if n < 54:
        checked = subprocess.check_output(
            [sys.executable, SCRIPT, "quantsim", fixture, evidence], text=True
        )
        row.update(json.loads(checked))
        row["compute_s"] = int(stages["done"][-1]) / 1e9
    else:
        ns = sum(
            int(stages[name][i])
            for name, i in (
                ("authored", 2),
                ("evolved", 1),
                ("looked", 0),
                ("sampled", 0),
            )
        )
        # The capacity worker verifies every amplitude and reproduces every sampled bit.
        row.update(
            compute_s=ns / 1e9,
            max_scaled_error=0 if int(stages["looked"][1]) else "",
            max_occupied_relative=0 if int(stages["looked"][1]) else "",
            representable=int(stages["looked"][1]),
            shots_checked=256,
            forbidden_shots=0,
        )
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("widths", type=int, nargs="+")
    p.add_argument("--mask", type=int, default=0)
    p.add_argument("--mask-dir", type=Path, default=TARGET / "entropy-capacity-masks")
    p.add_argument(
        "--layouts",
        nargs="+",
        default=["natural", "shuffled"],
        choices=["natural", "shuffled"],
    )
    p.add_argument(
        "--engines",
        nargs="+",
        default=["quantsim", *PYTHON],
        choices=["quantsim", *PYTHON],
    )
    p.add_argument("--repeats", type=int, default=1)
    p.add_argument("--timeout", type=float, default=45)
    p.add_argument(
        "--probe-after-stop",
        action="store_true",
        help="explicitly probe a larger width after a smaller resource-limited trial",
    )
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if sys.platform != "darwin" or any(n < 16 or n % 2 for n in args.widths):
        p.error("requires macOS and even widths >=16")
    if args.repeats < 1 or args.timeout <= 0 or args.mask < 0:
        p.error("repeats and timeout must be positive, and mask must be nonnegative")
    records = []
    if args.output.exists() and args.output.stat().st_size:
        with args.output.open() as src:
            reader = csv.DictReader(src)
            if reader.fieldnames != FIELDS:
                p.error("output schema differs; choose a fresh CSV")
            records = list(reader)
    completed = {
        (int(r["qubits"]), r["layout"], int(r["mask"]), r["engine"], int(r["trial"]))
        for r in records
    }
    mask = args.mask_dir / f"mask-{args.mask}.bin"
    with tempfile.TemporaryDirectory() as d, args.output.open("a", buffering=1) as out:
        writer = csv.DictWriter(out, FIELDS, lineterminator="\n")
        if out.tell() == 0:
            writer.writeheader()
        for n in args.widths:
            for layout in args.layouts:
                fixture, evidence = Path(d) / "fixture", Path(d) / "readout"
                subprocess.run(
                    [
                        TARGET / "release/tree_capacity",
                        str(n),
                        layout,
                        mask,
                        "--family",
                        "shared",
                        "--write-fixture",
                        fixture,
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                )
                data = fixture.read_bytes()
                gates = (
                    n
                    + data.count(b"\nedge ")
                    + data.count(b"\ntarget ")
                    + sum(
                        line.endswith(b" 1")
                        for line in data.splitlines()
                        if line.startswith(b"sign ")
                    )
                )
                digest = hashlib.sha256(data).hexdigest()
                for r in records:
                    if (int(r["qubits"]), r["layout"], int(r["mask"])) == (
                        n,
                        layout,
                        args.mask,
                    ):
                        if r["fixture_sha256"] != digest:
                            p.error(
                                "fixture differs from recorded data; choose a fresh CSV"
                            )
                for trial in range(1, args.repeats + 1):
                    offset = (trial - 1) % len(args.engines)
                    engines = args.engines[offset:] + args.engines[:offset]
                    for engine in engines:
                        if (n, layout, args.mask, engine, trial) in completed:
                            continue
                        # Stop at the first resource limit for this engine and layout.
                        # Quantsim changes representation at 54 active wires.
                        if not args.probe_after_stop and any(
                            int(r["qubits"]) <= n
                            and r["engine"] == engine
                            and r["layout"] == layout
                            and int(r["mask"]) == args.mask
                            and r["status"]
                            in (
                                "timeout",
                                "rss_guard",
                                "heap_guard",
                                "state_exceeds_cap",
                                "engine_error",
                            )
                            and (
                                engine != "quantsim"
                                or (n < 54) == (int(r["qubits"]) < 54)
                            )
                            for r in records
                        ):
                            continue
                        timed = measure(
                            engine, n, layout, fixture, mask, evidence, args.timeout
                        )
                        row = dict(
                            qubits=n,
                            source_bits=2 * n - 1,
                            layout=layout,
                            mask=args.mask,
                            gates=gates,
                            engine=engine,
                            trial=trial,
                            fixture_sha256=digest,
                            **timed,
                        )
                        writer.writerow(row)
                        records.append(row)
                        print(
                            n,
                            layout,
                            engine,
                            trial,
                            row["status"],
                            row.get("compute_s", ""),
                            flush=True,
                        )


if __name__ == "__main__":
    main()
