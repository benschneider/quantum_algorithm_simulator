"""Check local dense blocks against a two-branch reference on a connected register."""
import csv
import math
import random
import resource
import sys
import time

from block_select import select_plan
from run import fixture
from shared_tensor import evaluate, network
import numpy as np

CORE = 8
WIDTH = 100
SEED = 53


def circuit(width):
    core = fixture(CORE, SEED, "mixed")
    rng = random.Random(2081)
    angles = [float(np.float32(rng.uniform(1.3, 1.8))) for _ in range(CORE, width)]
    chain = [0, *range(CORE, width)]
    ops = core + [f"CX {a} {b}" for a, b in zip(chain, chain[1:])]
    ops.extend(f"Ry {q} {angle}" for q, angle in enumerate(angles, CORE))
    return ops + ["H 0"], angles


def oracle(width, angles, addresses):
    from frame_rank import append
    from qulacs import QuantumCircuit, QuantumState

    def dense(n, steps):
        state = QuantumState(n)
        physical = QuantumCircuit(n)
        for line in steps:
            append(physical, line.split())
        physical.update_quantum_state(state)
        return state.get_vector()

    core = dense(CORE, fixture(CORE, SEED, "mixed"))
    matrices = []
    for angle in angles:
        c, s = math.cos(angle / 2), math.sin(angle / 2)
        matrices.append(((c, -s), (s, c)))

    def amplitude(address, gates):
        # The CX chain makes all tail input bits equal to the original core bit 0.
        # The final H coherently combines both possibilities for that bit.
        branches = []
        for old in (0, 1):
            coeff = core[(address & ((1 << CORE) - 2)) | old]
            coeff *= (-1 if old and address & 1 else 1) / math.sqrt(2)
            branches.append(coeff * math.prod(
                matrix[(address >> q) & 1][old]
                for q, matrix in enumerate(gates, CORE)
            ))
        return sum(branches)

    # Independently check the closed form on every amplitude of a smaller chain.
    small = CORE + 3
    ops, _ = circuit(small)
    check = [amplitude(i, matrices[:small - CORE]) for i in range(1 << small)]
    assert np.max(np.abs(dense(small, ops) - check)) < 1e-14
    assert width == CORE + len(matrices)
    return np.array([amplitude(i, matrices) for i in addresses])


def main():
    ops, angles = circuit(WIDTH)
    rng = random.Random(2598)
    queries = [0, (1 << WIDTH) - 1, *(rng.getrandbits(WIDTH) for _ in range(254))]
    assert len(set(queries)) == 256

    start = time.perf_counter()
    nodes = network(WIDTH, ops)
    predicted_ns, open_bits, plan = select_plan(nodes, queries)
    ready = time.perf_counter()
    actual, contractions, hits, cached = evaluate(nodes, queries, plan, True)
    end = time.perf_counter()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss /= 2**20 if sys.platform == "darwin" else 1024

    expected = oracle(WIDTH, angles, queries)
    assert np.all(np.abs(expected) > 0)
    error = np.abs(actual - expected)
    rel = error / np.abs(expected)
    assert np.all(rel < 1e-12), rel.max()
    cols = {
        "qubits": WIDTH, "core": CORE, "gates": len(ops), "queries": len(queries),
        "open_bits": open_bits, "largest_block_bytes": 16 << open_bits,
        "full_state_complex128_bytes": 16 << WIDTH,
        "cache_bytes": cached, "contractions": contractions, "cache_hits": hits,
        "estimated_eval_ms": predicted_ns / 1e6, "planning_ms": (ready - start) * 1e3,
        "eval_ms": (end - ready) * 1e3, "total_ms": (end - start) * 1e3,
        "peak_mib_before_oracle": rss, "min_abs_reference": np.abs(expected).min(),
        "max_abs_reference": np.abs(expected).max(), "max_abs_error": error.max(),
        "max_relative_error": rel.max(),
    }
    writer = csv.DictWriter(sys.stdout, fieldnames=cols, lineterminator="\n")
    writer.writeheader()
    writer.writerow(cols)


if __name__ == "__main__":
    main()
