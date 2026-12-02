"""Compare both decoders on two serializations of the same 12-qubit mix4 gate."""
import argparse
import csv
from pathlib import Path
import subprocess

from run import measure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path)
    parser.add_argument("streaming", type=Path)
    parser.add_argument("--work", type=Path, default=Path("target/matrix-stream/results"))
    args = parser.parse_args()
    builds = [("previous", args.previous.resolve()), ("streaming", args.streaming.resolve())]
    work = args.work
    work.mkdir(parents=True, exist_ok=True)
    rows = work / "rows.json"
    saved = work / "saved.json"
    subprocess.run([builds[0][1], "generate", rows, "12", "mix4"], check=True)
    subprocess.run([builds[0][1], "resave", rows, saved], check=True)
    layouts = [("rows", rows), ("saved", saved)]
    with (work / "streaming-trials.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["trial", "layout", "build", "decode_ms", "peak_rss_mib"])
        for trial in range(8):
            for layout, path in (layouts if trial % 2 == 0 else reversed(layouts)):
                for name, exe in (builds if trial % 2 == 0 else reversed(builds)):
                    fields, rss = measure([exe, "decode", path])
                    writer.writerow([trial, layout, name, fields["decode_ms"], f"{rss:.3f}"])
            f.flush()
    reference = None
    for layout, path in layouts:
        for name, exe in builds:
            amplitudes = work / f"{layout}-{name}.bin"
            subprocess.run([exe, "load", path, amplitudes], check=True)
            data = amplitudes.read_bytes()
            assert len(data) == 8192 * 8
            if reference is None:
                reference = data
            assert data == reference, (layout, name)


if __name__ == "__main__":
    main()
