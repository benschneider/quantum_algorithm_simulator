"""Benchmark independent address chunks with a shared, read-only contraction plan."""
import time
from concurrent.futures import ThreadPoolExecutor

from block_select import select_plan
from shared_tensor import evaluate, network
import numpy as np


def run_blocks(n, ops, addresses, workers):
    """Return amplitudes, planning/evaluation ms, contraction count and cached bytes.

    The last two fields sum the per-chunk counts, including duplicate contractions
    and tensors cached by different chunks. Cached bytes are allocated tensor
    payload, and do not measure peak resident memory.
    """
    if workers < 1 or len(addresses) == 0:
        raise ValueError("expected a positive worker count and a nonempty batch")
    start = time.perf_counter()
    nodes = network(n, ops)
    _, _, compiled = select_plan(nodes, addresses)
    planned = time.perf_counter()

    chunks = min(workers, len(addresses))
    if chunks == 1:
        amplitudes, contractions, _, retained = evaluate(nodes, addresses, compiled, True)
    else:
        def evaluate_chunk(chunk):
            # evaluate() creates a private memo for this invocation.
            return evaluate(nodes, chunk, compiled, True)

        boundaries = [i * len(addresses) // chunks for i in range(chunks + 1)]
        slices = (addresses[a:b] for a, b in zip(boundaries, boundaries[1:]))
        with ThreadPoolExecutor(max_workers=chunks) as pool:
            results = list(pool.map(evaluate_chunk, slices))
        amplitudes = np.concatenate([result[0] for result in results])
        contractions = sum(result[1] for result in results)
        retained = sum(result[3] for result in results)
    finished = time.perf_counter()
    return amplitudes, (planned-start)*1000, (finished-planned)*1000, contractions, retained


def check():
    from frame_rank import append
    from run import fixture
    from qulacs import QuantumCircuit, QuantumState

    for n, ops in ((6, fixture(6, 53, "mixed")), (5, ["H 0", "CX 0 2", "T 2", "Ry 4 0.7"])):
        addresses = [7, 1, 0, 3, 8, 7, 23, 0, 4, 1, 13]
        circuit = QuantumCircuit(n)
        for op in ops:
            append(circuit, op.split())
        oracle = QuantumState(n)
        circuit.update_quantum_state(oracle)
        reference = oracle.get_vector()[addresses]
        single = run_blocks(n, ops, addresses, 1)[0]
        np.testing.assert_allclose(single, reference, atol=1e-14, rtol=0)
        for workers in (2, 4, 16):
            threaded = run_blocks(n, ops, addresses, workers)[0]
            np.testing.assert_array_equal(threaded.view("u8"), single.view("u8"))


if __name__ == "__main__":
    check()
    print("Two Qulacs fixtures passed, including repeated and unevenly split addresses.")
