"""Compare cancelled stars with ideal products at the exact stored Ry angles."""

import csv
import struct
import sys
from pathlib import Path

import mpmath as mp

from compare_release import run


def single(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def compare(binary):
    mp.mp.dps = 60
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("n", "case", "method", "max_abs", "relative_batch_l2"))
    for n in (16, 20, 22):
        angles = [
            mp.mpf(single(single(0.21) + single(single(0.09) * i))) for i in range(n)
        ]
        coeff = [(mp.cos(t / 2), mp.sin(t / 2)) for t in angles]
        end = (1 << n) - 1
        for kind in ("unequal", "real-triple"):
            rows, _ = run([binary, str(n), kind, "--query-only", "64"], 4)
            _, method, bits = rows[0]
            values = list(struct.iter_unpack(">dd", bytes.fromhex(bits)))
            assert len(values) == 64
            err, mass = [], []
            mask = 3 | (1 << (n - 1))
            for i, (re, im) in enumerate(values):
                x = i * end // 63
                expected = mp.fprod(p[(x >> q) & 1] for q, p in enumerate(coeff))
                if kind == "real-triple" and (x & mask) == mask:
                    expected = -expected
                err.append(abs(mp.mpc(re, im) - expected))
                mass.append(expected**2)
            writer.writerow(
                (
                    n,
                    kind,
                    method,
                    float(max(err)),
                    float(mp.sqrt(mp.fsum(e * e for e in err) / mp.fsum(mass))),
                )
            )


if __name__ == "__main__":
    compare(Path(sys.argv[1]).resolve())
