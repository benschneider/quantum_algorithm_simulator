"""Independent GF(2) rank diagnostic for the generated benchmark families."""

import csv
import sys
from functools import lru_cache
from paths_transfer import generate


@lru_cache(None)
def dimensions(w, seed, family):
    gates = generate(w, family, seed, 192)
    fixed = set(range(w))
    for i, (g, qs, _) in enumerate(gates):
        if len(qs) > 1:
            break
        if g in ("H", "Rx", "Ry"):
            fixed.discard(qs[0])
    # Keep only derivatives of affine wire bits with respect to internal
    # bits. Signs, constants and outputs do not enter this rank.
    masks = [0] * w
    n = 0
    for g, qs, _ in reversed(gates[i:]):
        t = qs[-1]
        if g in ("H", "Rx", "Ry"):
            masks[t] = 1 << n
            n += 1
        elif g == "CCNOT":
            masks[t] ^= 1 << n
            n += 1
        elif g in ("CX", "CY"):
            masks[t] ^= masks[qs[0]]
        elif g == "SWAP":
            masks[t], masks[qs[0]] = masks[qs[0]], masks[t]
    rows = {}
    for k in sorted(fixed, reverse=True):
        x = masks[k]
        while x:
            j = x.bit_length()
            if j not in rows:
                rows[j] = x
                break
            x ^= rows[j]
    return n, n - len(rows)


def audit(path):
    with open(path) as f:
        records = list(csv.DictReader(f))
    cells = {}
    for r in records:
        if r["version"] != "new":
            continue
        w, s, f, b = int(r["width"]), int(r["seed"]), r["family"], int(r["batch"])
        n, free = dimensions(w, s, f)
        predicted = (
            0 < n <= 16
            and n + w <= 64
            and free <= 6
            and (b << free) <= min(2 << w, 1 << 20)
        )
        assert predicted == (r["route"] == "ConstrainedPaths"), (
            w,
            s,
            f,
            b,
            n,
            free,
            r["route"],
        )
        cells[w, s, f, b] = (n, free)
    print(path, len(cells), "individual dispatch decisions verified")
    for w, f in sorted({(w, f) for w, s, f, b in cells}):
        print(
            w, f, sorted({v for (a, _, c, _), v in cells.items() if (a, c) == (w, f)})
        )


if __name__ == "__main__":
    for path in sys.argv[1:]:
        audit(path)
