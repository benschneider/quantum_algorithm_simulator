"""Compare the forced sparse and FFT arms of the public Fourier-window planner.

Use two disposable copies of the production core crate. In fourier_window.rs
replace only the selector's `let max_pairs = ...;` with `usize::MAX` (direct)
or `0usize` (FFT), leaving the declaration and terminating semicolon in place.
The historical direct full-export experiment also removed the `addresses.len()
< n` condition. Build each worker using public_trials.py --build DIR --manifest
COPY/Cargo.toml. Pass their DIR/worker paths followed by the destination CSV.
Use --full --widths 12 16 for the full-output sweep. These runs check both
the numerical result and the actual dispatched route in every worker process.
"""

import argparse
import csv
from pathlib import Path
import tempfile

from public_trials import measured, reference


def sweep(direct, fft, dest, widths, repeats, full=False):
    import numpy as np

    with dest.open("w", newline="") as f, tempfile.TemporaryDirectory() as tmp:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "wires intervals support outputs pairs_per_nlogn trial route public_ms peak_mib max_abs".split()
        )
        output = Path(tmp) / "amps"
        for width in widths:
            n = 1 << width
            for windows in (2, 8):
                count = n if full else 256
                supports = (
                    (1, 4, 8, 16)
                    if full
                    else tuple(
                        max(1, round(r * n * width / count))
                        for r in (1 / 32, 1 / 8, 1 / 4, 1 / 2, 1, 2)
                    )
                )
                for support in supports:
                    args = (width, windows, support, count, "complete")
                    expected = reference(*args)
                    for trial in range(repeats):
                        runs = [("FourierWindow", direct), ("FourierFft", fft)]
                        if trial % 2:
                            runs.reverse()
                        for route, exe in runs:
                            fields, _, rss = measured([exe, *args, "public", output], 1)
                            assert fields[0] == route, (args, fields)
                            actual = np.fromfile(output, dtype="<c16")
                            err = float(np.max(np.abs(actual - expected)))
                            assert err < 2e-5
                            writer.writerow(
                                [
                                    width,
                                    windows,
                                    support,
                                    count,
                                    count * support / (n * width),
                                    trial + 1,
                                    route,
                                    fields[1],
                                    f"{rss:.4f}",
                                    err,
                                ]
                            )
                    f.flush()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("direct", type=Path)
    ap.add_argument("fft", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--widths", type=int, nargs="+", default=[16, 12, 20])
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    sweep(
        args.direct.resolve(),
        args.fft.resolve(),
        args.dest,
        args.widths,
        args.repeats,
        args.full,
    )
