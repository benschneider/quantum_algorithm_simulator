"""Measure three JSON encodings of the same 4,096-row custom gate."""
import argparse
import csv
from itertools import permutations
import json
from pathlib import Path
import subprocess

from run import measure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("worker", type=Path)
    parser.add_argument("--work", type=Path, default=Path("target/sparse-json-layout"))
    args = parser.parse_args()
    worker = args.worker.resolve()
    work = args.work
    work.mkdir(parents=True, exist_ok=True)
    paths = {layout: work / f"{layout}.json" for layout in ("rows", "saved", "sparse")}
    subprocess.run([worker, "generate", paths["rows"], "12", "mix4"], check=True)
    for layout, command in [("saved", "resave"), ("sparse", "resave-sparse")]:
        subprocess.run([worker, command, paths["rows"], paths[layout]], check=True)

    matrix = json.loads(paths["sparse"].read_bytes())["steps"][0][0]["matrix"]["LittleEndian"]
    assert matrix["nrows"] == matrix["ncols"] == 4096
    assert len(matrix["row_offsets"]) == 4097
    assert len(matrix["col_indices"]) == len(matrix["values"]) == 16384
    assert all(re or im for re, im in matrix["values"])

    with (work / "layout-trials.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["trial", "layout", "file_bytes", "decode_ms", "peak_rss_mib"])
        for trial, order in enumerate(list(permutations(paths)) * 2):
            for name in order:
                path = paths[name]
                fields, rss = measure([worker, "decode", path])
                writer.writerow([trial, name, path.stat().st_size, fields["decode_ms"], f"{rss:.3f}"])
            f.flush()

    reference = None
    for name, path in paths.items():
        out = work / f"{name}.bin"
        subprocess.run([worker, "load", path, out], check=True)
        amplitudes = out.read_bytes()
        assert len(amplitudes) == 8192 * 8
        if reference is None:
            reference = amplitudes
        assert amplitudes == reference, name


if __name__ == "__main__":
    main()
