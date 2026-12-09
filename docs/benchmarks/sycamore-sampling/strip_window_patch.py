"""Compare direct and short-window evolution on a nested Sycamore patch."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

import cirq
import numpy as np

from depth_reference import DIGEST
from strip_mps import StripMPS
from strip_width import geometry, score
from strip_window import evolve_windows, squared_overlap, refine, with_cap


def run(args):
    _, groups, order, _, moments = geometry(args.source, args.columns, "columns")
    cap = args.cap
    start = time.perf_counter()
    if args.window:
        model, windows = evolve_windows(groups, moments, cap, args.work_cap, args.window, args.sweeps,
                                        count_crossings=args.count_crossings)
    else:
        model = StripMPS(groups, cap)
        model.evolve(moments, schedule="by-cut")
        windows = []
    elapsed = time.perf_counter() - start
    multiplier = 1 if sys.platform == "darwin" else 1024
    evolution_peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * multiplier
    readout = with_cap(model, 32)
    started = time.perf_counter()
    readout.round_bonds(32)
    readout_fits = []
    if args.readout_sweeps:
        readout_fits.append(squared_overlap(readout, model))
        for _ in range(args.readout_sweeps):
            refine(readout, model)
            readout_fits.append(squared_overlap(readout, model))
    readout_seconds = time.perf_counter() - started
    # The independently evolved target is accessed only after fitting ends.
    if args.ideal is None:
        ideal = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            moments, qubit_order=order).final_state_vector
    else:
        with args.ideal.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        if args.columns != 6 or digest != "bc60b98bb46736050347b7178756dc98ef7211e70f8b771531d313edc6f21479":
            raise ValueError("cached independent reference does not match the six-column patch")
        ideal = np.load(args.ideal, mmap_mode="r")
    before = score(ideal, model.a)
    after = score(ideal, readout.a)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * multiplier
    assert peak < 4 * 1024**3
    return dict(source_sha256=DIGEST, columns=args.columns, qubits=len(order), moments=len(moments),
                cap=cap, work_cap=args.work_cap if args.window else cap, window=args.window,
                sweeps=args.sweeps, count_crossings=args.count_crossings, readout_cap=32, evolution_seconds=elapsed,
                evolution_peak_bytes=evolution_peak, peak_through_scoring_bytes=peak,
                before_readout_compression=before, final=after, windows=windows,
                readout_seconds=readout_seconds, readout_target_fits=readout_fits)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--columns", type=int, choices=(4, 5, 6), required=True)
    p.add_argument("--cap", type=int, default=128)
    p.add_argument("--work-cap", type=int, default=192)
    p.add_argument("--window", type=int, default=8, help="zero selects direct evolution at cap")
    p.add_argument("--sweeps", type=int, choices=(0, 1, 2), default=1)
    p.add_argument("--readout-sweeps", type=int, choices=(0, 1, 2), default=0)
    p.add_argument("--count-crossings", action="store_true", help="count moments with inter-site gates")
    p.add_argument("--ideal", type=Path)
    print(json.dumps(run(p.parse_args()), allow_nan=False))
