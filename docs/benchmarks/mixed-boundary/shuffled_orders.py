"""Time budgeted block orders against direct compact lookup on the same inputs."""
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
from run import HERE, PROBES, build, fixture
from terminal_trials import SHOT_SEEDS
from thread_scaling import measured


def compare(before, forced, dest):
    dest.mkdir(exist_ok=True, parents=True)
    cases = [(layout, seed) for layout, seeds in (
        ("shuffled", (701, 809, 997)), ("original", (53, 197, 311)), ("layers", (701, 809, 997))
    ) for seed in seeds]
    with tempfile.TemporaryDirectory() as name, (dest / "timings.csv").open("w", newline="") as tf, (dest / "shots.csv").open("w", newline="") as sf:
        folder = Path(name)
        trials = csv.writer(tf, lineterminator="\n")
        shots = csv.writer(sf, lineterminator="\n")
        trials.writerow("layout seed trial position mode route workers ms peak_mib max_error_qulacs max_diff_before batch_sha256".split())
        shots.writerow("layout seed mode workers rng_seed shots sha256_ordered_le_u128 matches_before".split())
        (folder / "auto").mkdir()
        (folder / "compact").mkdir()
        binaries = {"before": before, "forced": forced,
                    "compact": build(folder / "compact", HERE / "terminal_lookup.rs", ("rayon",)),
                    "auto": build(folder / "auto", HERE / "native_block_lookup.rs", ("rayon",))}
        gates, queries, out, shot_file = (folder / k for k in ("gates", "queries", "out", "shot_file"))
        queries.write_text("\n".join(map(str, addresses(22, PROBES, "scattered"))))
        for layout, seed in cases:
            ops = fixture(22, seed, "mixed") if layout == "original" else random_gates(layout, seed)
            gates.write_text("\n".join(ops))
            reference = oracle(22, gates, queries, out)
            modes = ["before", "auto", "compact", "forced"] if layout == "shuffled" else ["before", "auto"]
            counts = (4, 10) if layout == "shuffled" else (10,)
            args = [22, gates, queries, out]
            measured([before, *args], 10)
            old = np.fromfile(out, "<c16")
            order = [(m, w) for m in modes for w in counts]
            rng = random.Random(seed)
            fingerprints = {}
            for pair in range(2):
                rng.shuffle(order)
                for offset, configs in enumerate((order, reversed(order))):
                    for pos, (mode, workers) in enumerate(configs):
                        out.unlink(missing_ok=True)
                        fields, _, rss = measured([binaries[mode], *args], workers)
                        route, ms = ("Compact", fields[0]) if mode == "compact" else fields
                        values = np.fromfile(out, "<c16")
                        assert values.shape == old.shape == reference.shape
                        err = np.max(np.abs(values - reference))
                        assert err < (1e-12 if route == "Blocks" else 1e-7)
                        digest = hashlib.sha256(values.tobytes()).hexdigest()
                        assert fingerprints.setdefault(mode, digest) == digest
                        if mode == "compact" or (layout == "shuffled" and route == "Compact"):
                            assert np.array_equal(values.view("<u8"), old.view("<u8"))
                        if mode == "forced":
                            assert route == "Blocks"
                        if mode == "auto":
                            expected_route = "Compact" if (layout, seed) == ("shuffled", 701) else "Blocks"
                            assert route == expected_route, (layout, seed, route)
                        trials.writerow([layout, seed, 1 + pair * 2 + offset, pos + 1, mode, route, workers,
                                         ms, f"{rss:.3f}", f"{err:.10g}", f"{np.max(np.abs(values-old)):.10g}", digest])
                tf.flush()
            if layout == "shuffled":
                for workers in counts:
                    for mode in modes:
                        shot_file.unlink(missing_ok=True)
                        measured([binaries[mode], *args, shot_file], workers)
                        stream = shot_file.read_bytes()
                        assert len(stream) == len(SHOT_SEEDS) * 256 * 16
                        if mode == "before" and workers == counts[0]:
                            expected = stream
                        assert stream == expected
                        for i, rng_seed in enumerate(SHOT_SEEDS):
                            digest = hashlib.sha256(stream[i*4096:(i+1)*4096]).hexdigest()
                            shots.writerow([layout, seed, mode, workers, rng_seed, 256, digest, True])
                sf.flush()
            print(layout, seed, "verified", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("forced", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    compare(args.before.resolve(), args.forced.resolve(), args.output)
