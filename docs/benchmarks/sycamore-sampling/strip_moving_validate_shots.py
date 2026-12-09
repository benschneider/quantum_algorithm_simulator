"""Compare the saved unrestricted shots with marginals of their generating state."""
import argparse
import json
from pathlib import Path

import numpy as np

from depth_reference import load_circuit
from published_slice import OPEN
from strip_full import CAP, SHOTS
from strip_moving import evolve_moving


def marginals(state, wires):
    state.move_center(0)
    rho = np.ones((1, 1), dtype=np.complex128)
    labels = {q: i for i, q in enumerate(wires)}
    values = np.empty(len(wires))
    for group, a in zip(state.groups, state.a, strict=True):
        left, physical, right = a.shape
        weighted = (rho @ a.reshape(left, -1)).reshape(left, physical, right)
        p = np.einsum("avr,avr->v", a.conj(), weighted).real
        np.testing.assert_allclose(p.sum(), 1., atol=1e-11, rtol=0)
        for i, q in enumerate(group):
            values[labels[q]] = p.reshape(-1, 2, 1 << (len(group)-1-i))[:, 1, :].sum()
        rho = a.reshape(-1, right).conj().T @ weighted.reshape(-1, right)
    return values


def report(source, shots):
    wires, moments = load_circuit(source)
    groups = [sorted((q for q in wires if q.col == c), key=lambda q: q.row)
              for c in sorted({q.col for q in wires})]
    state, _ = evolve_moving(groups, moments, CAP)
    expected = marginals(state, wires)
    fixed = sorted(set(range(len(wires))) - set(OPEN))
    ones = np.zeros(len(wires), dtype=np.int64)
    count = hits = 0
    with shots.open('rb') as handle:
        while raw := handle.read(16384 * (len(wires) + 1)):
            rows = np.frombuffer(raw, np.uint8).reshape(-1, len(wires) + 1)
            bits = rows[:, :-1] - ord('0')
            if np.any(bits > 1) or np.any(rows[:, -1] != 10):
                raise ValueError("invalid shot data")
            count += len(rows)
            hits += np.count_nonzero(~bits[:, fixed].any(axis=1))
            ones += bits.sum(axis=0, dtype=np.int64)
    if count != SHOTS:
        raise ValueError("incomplete shot file")
    errors = np.abs(ones / count - expected)
    return dict(shots=count, published_slice_hits=int(hits), observed_ones=ones.tolist(),
                generating_state_p1=expected.tolist(), max_abs_probability_error=float(errors.max()),
                max_abs_binomial_z=float(np.max(errors / np.sqrt(expected * (1-expected)/count))))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("shots", type=Path)
    args = p.parse_args()
    print(json.dumps(report(args.source, args.shots), indent=2, allow_nan=False))
