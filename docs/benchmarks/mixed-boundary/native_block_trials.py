"""Benchmark native automatic amplitude dispatch and validate its outputs."""
import argparse
import csv
import hashlib
from itertools import permutations
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile

from block_trials import addresses
from run import HERE, PROBES, build, fixture
from terminal_trials import SEEDS, SHOT_SEEDS, write_rows
from thread_scaling import measured
import numpy as np


def check_amplitudes(output, reference, threshold):
    actual = np.fromfile(output, "<c16")
    assert actual.shape == reference.shape
    error = float(np.max(np.abs(actual - reference)))
    assert np.isfinite(error) and error < threshold, (error, threshold)
    return error


def main(output_dir, raw_reference, before_worker=None):
    output_dir.mkdir(parents=True, exist_ok=True)
    with (HERE / "terminal-shot-reference.csv").open() as source:
        digests = {(int(row["circuit_seed"]), int(row["shot_seed"])): row["sha256_ordered_le_u128"]
                   for row in csv.DictReader(source)}
    trials, shots, comparisons = [], [], []
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name in ("native", "dense"):
            (folder / name).mkdir()
        native = build(folder / "native", HERE / "native_block_lookup.rs", ("rayon",))
        dense = build(folder / "dense", HERE / "bulk_handoff.rs", ("num_complex",))
        for workers in (1, 8):
            assert measured([native, "threads"], workers)[0] == [str(workers)]
        gates, queries, output, shot_file = (folder / f for f in ("gates", "queries", "out", "shots"))
        queries.write_text("\n".join(map(str, addresses(22, PROBES, "scattered"))))
        for case, seed in enumerate(SEEDS):
            ops = fixture(22, seed, "mixed")
            gates.write_text("\n".join(ops))
            prefix = len(fixture(22, seed, "terminal"))
            native_args = [native, 22, gates, queries, output]
            dense_args = [dense, 22, gates, prefix, "affine", queries, output]
            workers_by_method = {"auto": (native_args, 1), "dense8": (dense_args, 8)}
            if before_worker:
                workers_by_method["before"] = ([before_worker, *native_args[1:]], 1)
            subprocess.run([sys.executable, HERE / "run.py", "worker", "22", gates, queries, output], check=True)
            reference = np.fromfile(output, "<c16")
            assert reference.shape == (PROBES,) and np.isfinite(reference).all()
            if case == 0:
                for command, cap in workers_by_method.values():
                    measured(command, cap)
            orders = list(permutations(workers_by_method))
            for trial in range(6 if before_worker else 4):
                order = orders[(case + trial) % len(orders)]
                native_outputs = {}
                for method in order:
                    output.unlink(missing_ok=True)
                    command, workers = workers_by_method[method]
                    fields, cpu, rss = measured(command, workers)
                    if method == "dense8":
                        selected = "affine-dense"
                        elapsed, _, _ = fields
                    else:
                        selected, elapsed = fields
                    error = check_amplitudes(output, reference, 1e-12 if selected == "Blocks" else 1e-7)
                    if before_worker and method != "dense8":
                        native_outputs[method] = output.read_bytes()
                    trials.append((22, seed, len(ops), PROBES, trial + 1, method, selected, workers,
                                   elapsed, f"{cpu:.3f}", f"{rss:.3f}", f"{error:.10g}"))
                if native_outputs:
                    old, new = (native_outputs[key] for key in ("before", "auto"))
                    difference = np.max(np.abs(np.frombuffer(old, "<c16") - np.frombuffer(new, "<c16")))
                    comparisons.append((seed, trial + 1, len(old) // 16, str(old == new).lower(), f"{difference:.10g}"))
            (selected, _), _, _ = measured([*native_args, shot_file], 1)
            check_amplitudes(output, reference, 1e-12 if selected == "Blocks" else 1e-7)
            words = shot_file.read_bytes()
            bytes_per_seed = 256 * 16
            assert len(words) == len(SHOT_SEEDS) * bytes_per_seed
            if raw_reference:
                assert words == (raw_reference / f"b{seed}").read_bytes(), seed
            for i, shot_seed in enumerate(SHOT_SEEDS):
                digest = hashlib.sha256(words[i * bytes_per_seed:(i + 1) * bytes_per_seed]).hexdigest()
                assert digest == digests[seed, shot_seed], (seed, shot_seed, digest)
                shots.append((seed, shot_seed, 256, selected, digest, "true"))
            for method in workers_by_method:
                rows = [r for r in trials if r[1] == seed and r[5] == method]
                ms = statistics.median(float(r[8]) for r in rows)
                print(f"seed {seed} {method} {rows[0][6]} median {ms:.2f} ms", flush=True)
        write_rows(output_dir / "native-block-trials.csv",
                   "qubits seed gates queries trial method selected workers total_ms process_cpu_per_wall peak_mib qulacs_max_abs_error",
                   trials)
        write_rows(output_dir / "native-block-shots.csv",
                   "circuit_seed shot_seed shots selected sha256_ordered_le_u128 matches_preintegration", shots)
        if comparisons:
            write_rows(output_dir / "native-block-pairs.csv",
                       "circuit_seed trial amplitudes identical_bytes max_complex_difference", comparisons)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=HERE)
    parser.add_argument("--before-shots", type=Path, help="also compare original ordered b53/b197/b311 files byte for byte")
    parser.add_argument("--before-worker", type=Path, help="run the previous native lookup alongside both current methods in all six orders")
    args = parser.parse_args()
    main(args.output, args.before_shots, args.before_worker)
