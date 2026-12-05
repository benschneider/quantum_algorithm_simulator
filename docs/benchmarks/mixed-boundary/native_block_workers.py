"""Compare native indexed blocks and affine-to-dense as the Rayon pool grows."""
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
from terminal_trials import SEEDS, SHOT_SEEDS, write_rows
from thread_scaling import COUNTS, measured
import numpy as np


def orders(seed):
    configs = [(route, count) for route in ("blocks", "dense") for count in COUNTS]
    rng = random.Random(seed)
    for _ in range(2):
        rng.shuffle(configs)
        yield list(configs)
        yield list(reversed(configs))


def oracle(n, gates, queries, output):
    subprocess.run([sys.executable, HERE / "run.py", "worker", str(n), gates, queries, output],
                   check=True)
    amplitudes = np.fromfile(output, "<c16")
    assert amplitudes.shape == (PROBES,) and np.isfinite(amplitudes).all()
    return amplitudes


def check_amplitudes(output, reference, route):
    actual = np.fromfile(output, "<c16")
    assert actual.shape == reference.shape
    error = float(np.max(np.abs(actual - reference)))
    assert np.isfinite(error) and error < (1e-12 if route == "blocks" else 1e-7), (route, error)
    return actual, error


def run(output_dir, before_shots):
    output_dir.mkdir(exist_ok=True, parents=True)
    with (HERE / "terminal-shot-reference.csv").open() as source:
        gold = {(int(r["circuit_seed"]), int(r["shot_seed"])): r["sha256_ordered_le_u128"]
                for r in csv.DictReader(source)}
    trials, shots = [], []
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name in ("blocks", "dense"):
            (folder / name).mkdir()
        blocks = build(folder / "blocks", HERE / "native_block_lookup.rs", ("rayon",))
        dense = build(folder / "dense", HERE / "bulk_handoff.rs", ("num_complex",))
        for count in COUNTS:
            assert measured([blocks, "threads"], count)[0] == [str(count)]
        gates, queries, output, shot_file = (folder / name for name in ("gates", "queries", "output", "shots"))
        queries.write_text("\n".join(map(str, addresses(22, PROBES, "scattered"))))
        for seed in SEEDS:
            ops = fixture(22, seed, "mixed")
            gates.write_text("\n".join(ops))
            depth = len(fixture(22, seed, "terminal"))
            commands = {
                "blocks": [blocks, 22, gates, queries, output],
                "dense": [dense, 22, gates, depth, "affine", queries, output],
            }
            reference = oracle(22, gates, queries, output)
            if seed == SEEDS[0]:
                for cmd in commands.values():
                    measured(cmd, 1)
            for trial, order in enumerate(orders(seed), 1):
                batch, cell = {}, {}
                for position, (route, count) in enumerate(order, 1):
                    output.unlink(missing_ok=True)
                    fields, cpu, rss = measured(commands[route], count)
                    if route == "blocks":
                        selected, elapsed = fields
                        assert selected == "Blocks"
                    else:
                        elapsed, _, _ = fields
                    batch[route, count], err = check_amplitudes(output, reference, route)
                    cell[route, count] = [22, seed, len(ops), PROBES, trial, position, route, count,
                                          elapsed, f"{rss:.6f}", f"{cpu:.6f}", f"{err:.10g}"]
                for (route, count), z in batch.items():
                    single = batch[route, 1]
                    changed = np.any(z.view("<u8").reshape(-1, 2) != single.view("<u8").reshape(-1, 2), axis=1)
                    delta = np.max(np.abs(z - single))
                    assert delta < (1e-12 if route == "blocks" else 1e-7)
                    trials.append([*cell[route, count], int(changed.sum()), f"{delta:.10g}"])
                print(f"seed {seed} trial {trial}/4 finished", flush=True)
            # Dedicated fresh workers keep sampler costs out of lookup timings and RSS.
            for route, cmd in commands.items():
                one = None
                for count in COUNTS:
                    shot_file.unlink(missing_ok=True)
                    fields, _, _ = measured([*cmd, shot_file], count)
                    if route == "blocks":
                        assert fields[0] == "Blocks"
                    check_amplitudes(output, reference, route)
                    stream = shot_file.read_bytes()
                    size = 256 * 16
                    assert len(stream) == size * len(SHOT_SEEDS)
                    if count == 1:
                        one = stream
                    assert stream == one, (seed, route, count)
                    if route == "blocks" and before_shots:
                        assert stream == (before_shots / f"b{seed}").read_bytes()
                    for i, shot_seed in enumerate(SHOT_SEEDS):
                        digest = hashlib.sha256(stream[i*size:(i+1)*size]).hexdigest()
                        if route == "blocks":
                            assert digest == gold[seed, shot_seed]
                        shots.append([seed, route, count, shot_seed, 256, digest, "true",
                                      "true" if route == "blocks" else ""])
            print(f"seed {seed} shot streams verified", flush=True)
            for route in commands:
                medians = [statistics.median(float(r[8]) for r in trials
                                             if r[1] == seed and r[6] == route and r[7] == count)
                           for count in COUNTS]
                print(f"{seed} {route} ms: " + " ".join(f"{ms:.2f}" for ms in medians), flush=True)
            write_rows(output_dir / "trials.csv",
                       "qubits seed gates queries trial position route workers total_ms peak_mib cpu_per_wall "
                       "qulacs_max_abs_error changed_amplitudes_vs_one_worker max_abs_vs_one_worker", trials)
            write_rows(output_dir / "shots.csv",
                       "seed route workers shot_seed shots sha256_ordered_le_u128 matches_one_worker "
                       "matches_preintegration_grouped", shots)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path, default=HERE / "native-block-workers")
    parser.add_argument("--before-shots", type=Path,
                        help="add a byte-for-byte grouped-stream check against the original files b53/b197/b311")
    args = parser.parse_args()
    run(args.output, args.before_shots)
