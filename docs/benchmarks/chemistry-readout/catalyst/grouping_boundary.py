"""Hold the circuit fixed and move one distinct request across the path budget."""

import tempfile
import sys
from pathlib import Path
from itertools import product
import numpy as np
from compatibility import costed, generate, QuantumState, reference, save, measure


def fixtures(tmp, seeds=None):
    cases = {}
    for w, seed in product(
        [12, 16],
        seeds or ([1101, 1102, 1103] if len(sys.argv) == 3 else [1141, 1142, 1143]),
    ):
        n = 1 << w
        family = "full-spread-4"
        gates = generate(w, family, seed, 192)
        state = QuantumState(w)
        for g in gates:
            reference(g).update_quantum_state(state)
        v = state.get_vector()
        allowed = n // 8  # 16 paths per address; twice the vector length
        rng = np.random.default_rng(seed)
        keys = rng.permutation(n)
        for delta, order in product([-1, 0, 1], ["early", "late", "random"]):
            count = allowed + delta
            # A hot set at the beginning/end of the request list exercises
            # the repeat probe even for thousands of distinct keys.
            addr = np.r_[keys[:count], np.resize(keys[:32], n - count)]
            if order == "late":
                addr = addr[::-1]
            if order == "random":
                rng.shuffle(addr)
            assert costed(addr, np.ones(n, bool)) == count
            path = Path(tmp) / f"{w}-{seed}-{delta}-{order}"
            save(path, w, gates, addr)
            cases[w, seed, family, n, delta, order] = path, v[addr]
    return cases


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        measure(*sys.argv[1:3], fixtures(tmp), extra=("delta", "order"))
