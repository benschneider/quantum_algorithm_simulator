"""Compare two native public amplitude workers on identical mixed circuits."""
import argparse
import csv
import hashlib
from pathlib import Path
import random
import tempfile

import numpy as np
from block_trials import addresses
from native_block_workers import oracle
from random_block_scaling import random_gates
from run import HERE, PROBES, fixture
from terminal_trials import SHOT_SEEDS
from thread_scaling import measured


def compare(before, after, dest):
    cases = [(layout, seed) for layout, seeds in (("original", (53, 197, 311)),
             ("layers", (701, 809, 997)), ("shuffled", (701, 809, 997))) for seed in seeds]
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as name, (dest / "trials.csv").open("w", newline="") as out:
        root = Path(name)
        csvout = csv.writer(out, lineterminator="\n")
        csvout.writerow("layout seed trial version workers route ms peak_mib cpu_per_wall max_abs_qulacs batch_sha256".split())
        gates, queries, amplitudes = (root / file for file in ("gates", "queries", "amplitudes"))
        queries.write_text("\n".join(map(str, addresses(22, PROBES, "scattered"))))
        for layout, seed in cases:
            gates.write_text("\n".join(fixture(22, seed, "mixed") if layout == "original" else random_gates(layout, seed)))
            reference = oracle(22, gates, queries, amplitudes)
            counts = [4, 10] if layout == "shuffled" else [1, 4, 10]
            if (layout, seed) in (("layers", 701), ("original", 311)):
                counts.append(128)
            configs = [(version, count) for count in counts for version in ("before", "after")]
            rng = random.Random(seed)
            expected = None
            for pair in range(2):
                rng.shuffle(configs)
                for repeat, order in enumerate((configs, reversed(configs))):
                    for version, count in order:
                        exe = before if version == "before" else after
                        amplitudes.unlink(missing_ok=True)
                        fields, cpu, rss = measured([exe, 22, gates, queries, amplitudes], count)
                        method, elapsed = fields
                        vals = np.fromfile(amplitudes, "<c16")
                        assert vals.shape == reference.shape
                        error = float(np.max(np.abs(vals - reference)))
                        assert error < (1e-12 if method == "Blocks" else 1e-7)
                        fingerprint = method, hashlib.sha256(vals.tobytes()).hexdigest()
                        if expected is None:
                            expected = fingerprint
                        assert expected == fingerprint, (layout, seed, version, count)
                        csvout.writerow([layout, seed, 1 + pair * 2 + repeat, version, count, method,
                                         elapsed, f"{rss:.3f}", f"{cpu:.3f}", f"{error:.10g}", fingerprint[1]])
                    out.flush()
            print(layout, seed, expected[0], flush=True)
        with (HERE / "terminal-shot-reference.csv").open() as f:
            gold = {(int(r["circuit_seed"]), int(r["shot_seed"])): r["sha256_ordered_le_u128"] for r in csv.DictReader(f)}
        with (dest / "shots.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["seed", "workers", "shot_seed", "shots", "sha256_ordered_le_u128"])
            for seed in (53, 197, 311):
                gates.write_text("\n".join(fixture(22, seed, "mixed")))
                for count in (4, 10):
                    path = root / "shots"
                    fields, _, _ = measured([after, 22, gates, queries, amplitudes, path], count)
                    assert fields[0] == "Blocks"
                    data = path.read_bytes()
                    assert len(data) == 4096 * len(SHOT_SEEDS)
                    for i, shot_seed in enumerate(SHOT_SEEDS):
                        digest = hashlib.sha256(data[i*4096:(i+1)*4096]).hexdigest()
                        assert digest == gold[seed, shot_seed]
                        writer.writerow([seed, count, shot_seed, 256, digest])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("before", "after", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    compare(args.before.resolve(), args.after.resolve(), args.output)
