"""Compare both forced routes with automatic local-block selection on the same addresses.

The native handoff launches from the same wrapper in auto and forced runs. Worker
timings exclude interpreter startup and include any native launch and its file I/O.
The block path writes its output after timing. RSS is reported separately by the
wrapper process's wait4 and by the native child's wait4. The maximum of these
observations does not measure aggregate simultaneous residency.
"""
import argparse
import csv
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile

from bulk_handoff import measure
from run import HERE, build, fixture

import numpy as np


CASES = [
    (18, 5, 53, 256, "scattered"),
    (22, 1, 53, 256, "scattered"),
    (22, 5, 53, 256, "scattered"),
    (22, 5, 197, 256, "scattered"),
    (20, 5, 311, 256, "scattered"),
    (22, 5, 311, 256, "scattered"),
    (22, 5, 53, 1, "scattered"),
    (22, 5, 53, 4096, "clustered"),
    (22, 5, 53, 4096, "scattered"),
]
COLUMNS = (
    "qubits rounds seed gates addresses layout trial order mode route total_ms decision_ms "
    "eval_ms largest_block_bits estimated_block_ms estimated_dense_ms native_peak_mib "
    "worker_rusage_peak_mib max_observed_peak_mib qulacs_max_abs_error auto_forced_bit_mismatches"
).split()


def addresses(n, count, layout):
    rng = random.Random(737 + n)
    dim = 1 << n
    if layout == "clustered":
        # Uniformly choose an aligned block. All high bits are shared.
        offset = rng.randrange(dim // count) * count
        return [offset + value for value in rng.sample(range(count), count)]
    if count == 1:
        return [rng.randrange(1, dim - 1)]
    return [0, dim - 1, *rng.sample(range(1, dim - 1), count - 2)]


def run_case(folder, worker, case):
    n, rounds, seed, count, layout = case
    depth = len(fixture(n, seed, "terminal"))
    gates = fixture(n, seed, "mixed")[: depth + rounds * (2 * n + n // 2)]
    gate_file, addr_file, ref_file = (folder / x for x in ("gates", "addresses", "oracle"))
    gate_file.write_text("\n".join(gates))
    addr_file.write_text("\n".join(map(str, addresses(n, count, layout))))
    subprocess.run(
        [sys.executable, HERE / "run.py", "worker", str(n), gate_file, addr_file, ref_file],
        check=True,
    )
    reference = np.fromfile(ref_file, "<c16")
    assert reference.shape == (count,) and np.isfinite(reference).all()
    modes = ["auto", "affine", "blocks"]
    random.Random(n + rounds + count).shuffle(modes)
    for trial in range(1, 4):
        modes = modes[1:] + modes[:1]
        outputs, routes, records = {}, {}, []
        for pos, mode in enumerate(modes, 1):
            dest = folder / f"out-{mode}"
            dest.unlink(missing_ok=True)
            # Replay the published comparison on the full authored tensor network.
            cli_mode = mode + "-authored" if mode in ("auto", "blocks") else mode
            args = [sys.executable, HERE / "block_select.py", n, gate_file, addr_file,
                    dest, cli_mode, worker, depth]
            route, total, decision, evaluation, bits, block_est, dense_est, native_rss, worker_rss = measure(args)
            assert route in ("blocks", "affine") and (mode == "auto" or route == mode)
            actual = np.fromfile(dest, "<c16")
            assert actual.shape == reference.shape
            error = np.max(np.abs(actual - reference))
            assert np.isfinite(error) and error < (1e-12 if route == "blocks" else 1e-7), (case, mode, error)
            outputs[mode] = actual
            routes[mode] = route
            peak = max(float(worker_rss), float(native_rss))
            records.append((n, rounds, seed, len(gates), count, layout, trial, pos, mode, route, total,
                            decision, evaluation, bits, block_est, dense_est, native_rss, worker_rss,
                            f"{peak:.3f}", f"{error:.10g}"))
            print(case, trial, mode, route, f"{float(total):.1f} ms", flush=True)
            if mode == "blocks" and float(total) > 30_000:
                raise RuntimeError(f"Forced blocks exceeded 30 s on {case}; stopped repeated trials")
        diff = outputs["auto"].view("<u8") != outputs[routes["auto"]].view("<u8")
        mismatches = np.count_nonzero(diff.reshape(-1, 2).any(axis=1))
        assert mismatches == 0, (case, trial, routes["auto"], mismatches)
        yield [(*record, mismatches if record[8] == "auto" else "") for record in records]


def main(output):
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        worker = build(folder, HERE / "bulk_handoff.rs", ("num_complex",))
        with output.open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(COLUMNS)
            for case in CASES:
                values = {}
                for records in run_case(folder, worker, case):
                    writer.writerows(records)
                    f.flush()
                    for row in records:
                        values.setdefault(row[8], []).append(float(row[10]))
                print("median", case, {m: round(statistics.median(ts), 2) for m, ts in values.items()}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=HERE / "block-trials.csv")
    main(parser.parse_args().output)
