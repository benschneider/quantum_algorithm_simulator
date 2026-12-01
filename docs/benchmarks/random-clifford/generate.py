"""Generate the seeded all-to-all Clifford workload and independent Heisenberg reference."""

import hashlib
import itertools
import json
import random
import sys
from pathlib import Path

import numpy as np


def generate(n, path):
    rng = random.Random(53)
    layers = []
    with path.open("w") as f:
        for _ in range(24):
            hs = np.array([rng.choice([True, False]) for _ in range(n)])
            wires = list(range(n))
            rng.shuffle(wires)
            for is_h, group in itertools.groupby(range(n), key=hs.__getitem__):
                print("H" if is_h else "S", *group, file=f)
            print("TICK", file=f)
            print("CX", *wires, file=f)
            print("TICK", file=f)
            layers.append((hs, np.array(wires, dtype=np.int32)))
    # Propagate eight Z observables backward using an eight-bit lane mask per
    # wire. On the zero input any X component kills the expectation.
    x = np.zeros(n, dtype=np.uint8)
    z = x.copy()
    signs = np.uint8(0)
    for i in range(8):
        z[i * (n - 1) // 7] |= np.uint8(1 << i)
    for hs, shuffled in reversed(layers):
        a, b = shuffled[::2], shuffled[1::2]
        signs ^= np.bitwise_xor.reduce(x[a] & z[b] & ~(x[b] ^ z[a]))
        x[b] ^= x[a]
        z[a] ^= z[b]
        signs ^= np.bitwise_xor.reduce(x[hs] & z[hs], initial=0)
        x[hs], z[hs] = z[hs], x[hs]
        phase = ~hs
        signs ^= np.bitwise_xor.reduce(x[phase] & ~z[phase], initial=0)
        z[phase] ^= x[phase]
    flip = int(np.bitwise_or.reduce(x))
    expected = [
        0 if (flip >> i) & 1 else 1 - 2 * ((int(signs) >> i) & 1) for i in range(8)
    ]
    return dict(
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        gates=36 * n,
        expectations=expected,
    )


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(exist_ok=True, parents=True)
    for width in map(int, sys.argv[2:]):
        print(width, flush=True)
        info = generate(width, out / f"{width}.stim")
        (out / f"{width}.json").write_text(json.dumps(info))
