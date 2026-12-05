"""Time terminal permutation readout before selection and verify ordered shots.

Run from the Qulacs environment. Each timing includes the entire requested batch.
The Rust compact API and the Python block prototype are reported separately.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile

from block_trials import addresses
from run import HERE, PROBES, build, fixture
from thread_scaling import measured
import numpy as np


SEEDS = (53, 197, 311)
ORDERS = ("original_blocks", "remapped_auto", "dense8", "rust_compact")
SHOT_SEEDS = (42, 159, 1027)


def write_rows(path, header, rows):
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def sample_checks(folder, native, seed, gates, query_file, output, reference, digests):
    shot_file = folder / "shots"
    (total, depth), _, _ = measured([native, 22, gates, query_file, output, shot_file], 1)
    assert int(depth) == 313
    values = np.fromfile(output, "<c16")
    assert values.shape == reference.shape and np.max(np.abs(values-reference)) < 1e-7
    words = shot_file.read_bytes()
    assert len(words) == 16 * 256 * len(SHOT_SEEDS)
    for i, shot_seed in enumerate(SHOT_SEEDS):
        chunk = words[i*4096:(i+1)*4096]
        digest = hashlib.sha256(chunk).hexdigest()
        assert digest == digests[seed, shot_seed], (seed, shot_seed, digest)
        yield seed, shot_seed, 256, depth, digest, "true"


def main(outdir):
    outdir.mkdir(parents=True, exist_ok=True)
    with (HERE / "terminal-shot-reference.csv").open() as file:
        digests = {(int(r["circuit_seed"]), int(r["shot_seed"])): r["sha256_ordered_le_u128"]
                   for r in csv.DictReader(file)}
    rows, shots = [], []
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        (p / "dense").mkdir()
        (p / "compact").mkdir()
        dense = build(p / "dense", HERE / "bulk_handoff.rs", ("num_complex",))
        compact = build(p / "compact", HERE / "terminal_lookup.rs", ("rayon",))
        assert measured([compact, "threads"], 8)[0] == ["8"]
        assert measured([compact, "threads"], 1)[0] == ["1"]
        gates, query_file, output = (p / k for k in ("gates", "queries", "out"))
        indices = addresses(22, PROBES, "scattered")
        query_file.write_text("\n".join(map(str, indices)))
        for seed in SEEDS:
            ops = fixture(22, seed, "mixed")
            gates.write_text("\n".join(ops))
            depth = len(fixture(22, seed, "terminal"))
            subprocess.run([sys.executable, HERE / "run.py", "worker", "22", gates, query_file, output], check=True)
            reference = np.fromfile(output, "<c16")
            assert reference.size == PROBES and np.isfinite(reference).all()
            dense_args = [dense, 22, gates, depth, "affine", query_file, output]
            compact_args = [compact, 22, gates, query_file, output]
            # Exclude the first launch of the freshly linked native executables.
            if seed == SEEDS[0]:
                measured(dense_args, 8)
                measured(compact_args, 1)
            # Verify the actual source depth and inverse map independently.
            lines = subprocess.check_output([dense, "22", gates, str(len(ops)), "remap", query_file], text=True).splitlines()
            source_depth, *mapped = map(int, lines)
            assert source_depth == len(ops) - 11
            expected_indices = indices.copy()
            for op in reversed(ops[source_depth:]):
                name, c, t = op.split()
                assert name == "CX"
                expected_indices = [a ^ (((a >> int(c)) & 1) << int(t)) for a in expected_indices]
            assert mapped == expected_indices
            order = list(ORDERS)
            random.Random(2026 + seed).shuffle(order)
            for trial in range(1, 5):
                for method in order:
                    cap = 8 if method == "dense8" else 1
                    src_depth, selected = "", ""
                    output.unlink(missing_ok=True)
                    if method == "original_blocks":
                        args = [sys.executable, HERE / "thread_scaling.py", "worker", 22, gates,
                                query_file, output, "blocks", 1]
                        (total, *_), cpu, rss = measured(args, cap)
                        selected, src_depth = "blocks", len(ops)
                    elif method == "remapped_auto":
                        args = [sys.executable, HERE / "block_select.py", 22, gates, query_file,
                                output, "auto", dense, depth]
                        (selected, total, *_), cpu, rss = measured(args, cap)
                        # The shared Rust suffix scanner supplies the prefix to the planner.
                        src_depth = source_depth
                    elif method == "rust_compact":
                        (total, src_depth), cpu, rss = measured(compact_args, cap)
                        assert int(src_depth) == len(ops) - 11
                        selected = "compact"
                    else:
                        (total, *_), cpu, rss = measured(dense_args, cap)
                        selected, src_depth = "affine-dense", len(ops)
                    v = np.fromfile(output, "<c16")
                    assert v.shape == reference.shape
                    err = float(np.max(np.abs(v-reference)))
                    tol = 1e-12 if selected == "blocks" else 1e-7
                    assert np.isfinite(err) and err < tol, (seed, method, err)
                    rows.append((22, seed, len(ops), PROBES, trial, method, selected, cap,
                                 src_depth, total, f"{cpu:.3f}", f"{rss:.3f}", f"{err:.10g}"))
                order = order[1:] + order[:1]
                print(f"seed {seed}, trial {trial}/4 complete", flush=True)
            shots.extend(sample_checks(p, compact, seed, gates, query_file, output, reference, digests))
            write_rows(outdir / "terminal-remap-trials.csv",
                       "qubits seed gates queries trial method selected workers source_steps total_ms process_cpu_per_wall peak_mib qulacs_max_abs_error", rows)
            write_rows(outdir / "terminal-remap-shots.csv",
                       "circuit_seed shot_seed shots source_steps actual_sha256_ordered_le_u128 matches_preintegration", shots)
            print(seed, {m: round(statistics.median(float(r[9]) for r in rows if r[1] == seed and r[5] == m), 2)
                         for m in ORDERS}, flush=True)


def compare_rust(outdir, before_shots):
    """Interleave the previous and new native readout on an identical authored circuit."""
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        (p / "full").mkdir()
        (p / "remapped").mkdir()
        full = build(p / "full", HERE / "worker.rs")
        remapped = build(p / "remapped", HERE / "terminal_lookup.rs", ("rayon",))
        gates, queries, out = (p / k for k in ("gates", "queries", "out"))
        queries.write_text("\n".join(map(str, addresses(22, PROBES, "scattered"))))
        for seed in SEEDS:
            gates.write_text("\n".join(fixture(22, seed, "mixed")))
            subprocess.run([sys.executable, HERE / "run.py", "worker", "22", gates, queries, out], check=True)
            ref = np.fromfile(out, "<c16")
            assert ref.size == PROBES and np.isfinite(ref).all()
            args = [22, gates, queries, out]
            if seed == SEEDS[0]:
                measured([full, *args], 1)
                measured([remapped, *args], 1)
            if before_shots:
                measured([remapped, *args, p / "shots"], 1)
                assert (p / "shots").read_bytes() == (before_shots / f"b{seed}").read_bytes()
            for trial in range(4):
                pair = ("full", "remapped") if trial % 2 == 0 else ("remapped", "full")
                results, batch = {}, []
                for mode in pair:
                    if mode == "full":
                        (route, evolve, lookup), cpu, rss = measured([full, *args], 1)
                        assert route == "Grouped"
                        elapsed = float(evolve) + float(lookup)
                    else:
                        (elapsed, prefix), cpu, rss = measured([remapped, *args], 1)
                        assert int(prefix) == 313
                    actual = np.fromfile(out, "<c16")
                    assert actual.shape == ref.shape
                    error = np.max(np.abs(actual-ref))
                    assert np.isfinite(error) and error < 1e-7, (mode, seed, error)
                    results[mode] = actual
                    batch.append([22, seed, PROBES, trial+1, mode, f"{float(elapsed):.6f}",
                                  f"{cpu:.3f}", f"{rss:.3f}", f"{error:.10g}"])
                change = np.max(np.abs(results["full"]-results["remapped"]))
                rows.extend([*r, f"{change:.10g}"] for r in batch)
            write_rows(outdir / "terminal-native-trials.csv",
                       "qubits seed queries trial method total_ms process_cpu_per_wall peak_mib qulacs_max_abs_error max_abs_between_native_paths", rows)
            print("native", seed, {m: round(statistics.median(float(r[5]) for r in rows if r[1] == seed and r[4] == m), 2)
                                   for m in ("full", "remapped")}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=HERE)
    parser.add_argument("--rust-comparison", action="store_true")
    parser.add_argument("--before-shots", type=Path, help="also compare original raw shot files b53/b197/b311 in native comparison")
    args = parser.parse_args()
    if args.rust_comparison:
        compare_rust(args.output, args.before_shots)
    else:
        main(args.output)
