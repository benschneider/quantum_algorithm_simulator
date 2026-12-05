"""Indexed amplitude batches on mixed circuits with matched gate counts."""
import csv
import hashlib
from pathlib import Path
import random
import tempfile

from block_trials import addresses
from native_block_workers import oracle
from run import HERE, PROBES, build, fixture
from thread_scaling import measured
import numpy as np


WIDTH = 22
SEEDS = (701, 809, 997)
FIELDS = ("layout seed gates trial position engine method workers total_ms "
          "peak_mib process_cpu_per_wall max_qulacs_error batch_sha256").split()


def random_gates(layout, seed):
    rng = random.Random(seed)
    singles = ["H"] * 22 + ["T"] * 6
    singles += [f"{g} {rng.uniform(-2.5, 2.5):.10g}" for g in ("Ry", "Rz") for _ in range(110)]
    rng.shuffle(singles)
    ops = []

    def single(spec, wire):
        name, *params = spec.split()
        return " ".join((name, str(wire), *params))

    if layout == "shuffled":
        order = singles + ["CX"] * 76
        rng.shuffle(order)
        for spec in order:
            if spec == "CX":
                a, b = rng.sample(range(WIDTH), 2)
                ops.append(f"CX {a} {b}")
            else:
                ops.append(single(spec, rng.randrange(WIDTH)))
    else:
        assert layout == "layers"
        for layer in range(7):
            gates = singles[layer::7]
            wires = rng.sample(range(WIDTH), WIDTH) + rng.sample(range(WIDTH), WIDTH)
            ops.extend(single(spec, wire) for spec, wire in zip(gates, wires))
            pairs = rng.sample(range(WIDTH), WIDTH)
            for i in range(0, 20 if layer == 6 else 22, 2):
                ops.append(f"CX {pairs[i]} {pairs[i + 1]}")
    assert len(ops) == 324
    return ops


def run():
    dest = HERE / "native-block-workers" / "random-scaling.csv"
    cases = [("original", 311)] + [(layout, seed) for seed in SEEDS for layout in ("layers", "shuffled")]
    with tempfile.TemporaryDirectory() as name, dest.open("w", newline="") as output:
        root = Path(name)
        table = csv.writer(output, lineterminator="\n")
        table.writerow(FIELDS)
        for name in ("auto", "dense"):
            (root / name).mkdir()
        auto = build(root / "auto", HERE / "native_block_lookup.rs", ("rayon",))
        dense = build(root / "dense", HERE / "bulk_handoff.rs", ("num_complex",))
        for count in (4, 10, 32, 128):
            assert measured([auto, "threads"], count)[0] == [str(count)]
        gates, queries, amps = (root / name for name in ("gates", "queries", "out"))
        queries.write_text("\n".join(map(str, addresses(WIDTH, PROBES, "scattered"))))
        for layout, seed in cases:
            original = layout == "original"
            gates.write_text("\n".join(fixture(WIDTH, seed, "mixed") if original else random_gates(layout, seed)))
            reference = oracle(WIDTH, gates, queries, amps)
            assert np.any(np.abs(reference) > 1e-8)
            depth = len(fixture(WIDTH, seed, "terminal")) if original else 0
            commands = {"auto": [auto, WIDTH, gates, queries, amps],
                        "dense": [dense, WIDTH, gates, depth, "affine" if original else "dense", queries, amps]}
            counts = (4, 10, 32, 128) if original or (layout, seed) == ("layers", SEEDS[0]) else (4, 10)
            order = [(engine, count) for engine in commands for count in counts]
            rng = random.Random(seed)
            fingerprints = {}
            for pair in range(2):
                rng.shuffle(order)
                for offset, sequence in enumerate((order, reversed(order))):
                    trial = 1 + pair * 2 + offset
                    for position, (engine, count) in enumerate(sequence, 1):
                        amps.unlink(missing_ok=True)
                        fields, cpu, rss = measured(commands[engine], count)
                        method, elapsed = fields if engine == "auto" else ("Dense", fields[0])
                        values = np.fromfile(amps, "<c16")
                        assert values.shape == reference.shape
                        error = float(np.max(np.abs(values - reference)))
                        # The grouped fallback and dense path consume f32 gate coefficients.
                        assert error < (1e-12 if method == "Blocks" else 1e-7), (layout, seed, method, error)
                        digest = hashlib.sha256(values.tobytes()).hexdigest()
                        assert (method, digest) == fingerprints.setdefault(engine, (method, digest))
                        table.writerow([layout, seed, 324, trial, position, engine, method, count,
                                        elapsed, f"{rss:.3f}", f"{cpu:.3f}", f"{error:.9g}", digest])
                    output.flush()
                    print(layout, seed, trial, fingerprints["auto"][0], flush=True)


if __name__ == "__main__":
    run()
