"""Append a Pauli readout to one generated Clifford circuit for a signed check.

Usage: python random-clifford-witness.py INPUT.stim OUTPUT.stim WIDTH.
Qubit zero's final Z expectation must equal the printed sign. The input
benchmark measures ordinary one-wire Z expectations on the unaltered state.
"""

import sys
from pathlib import Path


def write_witness(source, destination, width):
    # Track U Z_0 U† as a sign times a product of I, X, Y, Z.
    x, z = bytearray(width), bytearray(width)
    z[0] = 1
    sign = 0
    with source.open() as src, destination.open("w") as out:
        for line in src:
            out.write(line)
            gate, *args = line.split()
            wires = iter(map(int, args))
            if gate == "TICK":
                continue
            for a in wires:
                if gate == "H":
                    sign ^= x[a] & z[a]
                    x[a], z[a] = z[a], x[a]
                elif gate == "S":
                    sign ^= x[a] & z[a]
                    z[a] ^= x[a]
                elif gate == "CX":
                    b = next(wires)
                    sign ^= x[a] & z[b] & (x[b] ^ z[a] ^ 1)
                    x[b] ^= x[a]
                    z[a] ^= z[b]
                else:
                    raise ValueError(gate)
        support = [q for q in range(width) if x[q] or z[q]]

        def layer(gate, wires):
            if wires:
                print(gate, *wires, file=out)
                print("TICK", file=out)

        # Measuring Y requires S† then H. S† = S cubed.
        ys = [q for q in support if x[q] and z[q]]
        for _ in range(3):
            layer("S", ys)
        layer("H", [q for q in support if x[q]])
        # A balanced parity tree keeps every layer disjoint.
        active = support
        while len(active) > 1:
            layer("CX", [q for a, b in zip(active[::2], active[1::2]) for q in (b, a)])
            active = active[::2]
        if active[0] != 0:
            for endpoints in ((active[0], 0), (0, active[0]), (active[0], 0)):
                layer("CX", endpoints)
    return 1 - 2 * sign, len(support)


if __name__ == "__main__":
    expected, weight = write_witness(
        Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
    )
    print(f"{expected},{weight}")
