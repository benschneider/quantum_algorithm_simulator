"""Count occupied pair keys and construct equal-gate boundary controls for mask 5."""
import csv
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MASKS = ROOT / "target/entropy-capacity-masks"
CONTROLS = ROOT / "target/phase-edge-controls"
CAPACITY = 14_680_064
N = 6258


def counts(mask, widths):
    """Count each nonzero pair once, even when authored as two quarter turns."""
    result = {}
    distinct = doubles = signs = 0
    for j in range(max(widths)):
        start = j*j
        signs += (mask[start//8] >> (start%8)) & 1
        start += 1
        stop = start + 2*j
        values = int.from_bytes(mask[start//8:(stop+7)//8], "little") >> (start%8)
        low_positions = ((1 << (2*j))-1)//3
        lo = values & low_positions
        hi = (values >> 1) & low_positions
        distinct += (lo | hi).bit_count()
        doubles += (hi & ~lo).bit_count()
        width = j+1
        if width in widths:
            result[width] = (distinct, width+signs+1+distinct+doubles)
    return result


with (HERE / "phase-capacity.csv").open() as src:
    rows = list(csv.DictReader(src))
assert len(rows) == len({(r["mask"], r["width"]) for r in rows})
with (HERE / "phase-edge-counts.csv").open("w") as dest:
    writer = csv.writer(dest, lineterminator="\n")
    writer.writerow(["width","mask","gates","occupied_pairs","spare_keys","observed_status"])
    for group in sorted({int(r["mask"]) for r in rows}):
        mask_rows = [r for r in rows if int(r["mask"]) == group]
        mask = (MASKS / f"mask-{group}.bin").read_bytes()
        assert {r["mask_file_sha256"] for r in mask_rows} == {hashlib.sha256(mask).hexdigest()}
        by_width = counts(mask, {int(r["width"]) for r in mask_rows})
        for r in mask_rows:
            n = int(r["width"])
            keys, gates = by_width[n]
            assert gates == int(r["gates"])
            assert (keys <= CAPACITY) == (r["status"] == "fits")
            writer.writerow([n,group,gates,keys,CAPACITY-keys,r["status"]])

# Move a quarter turn from a two-gate pair to an unused pair. Both now
# have one gate. Only the number of occupied keys increases. Keep the
# input signs and edges incident on the readout hub unchanged.
base = bytearray((MASKS / "mask-5.bin").read_bytes())
edges, gates = counts(base, {N})[N]
needed = CAPACITY+1-edges
assert needed > 0
def weight_at(start):
    low = (base[start//8] >> (start%8)) & 1
    high = (base[(start+1)//8] >> ((start+1)%8)) & 1
    return low + 2*high


zeros, twos = [], []
for j in range(2, N):
    for i in range(1,j):
        start = j*j + 1 + 2*i
        weight = weight_at(start)
        if weight == 0 and len(zeros) < needed:
            zeros.append(start)
        if weight == 2 and len(twos) < needed:
            twos.append(start)
    if len(zeros) == len(twos) == needed:
        break
assert len(zeros) == len(twos) == needed
CONTROLS.mkdir(exist_ok=True)
for i, (zero, two) in enumerate(zip(zeros, twos), 1):
    for k in (zero, two, two+1):
        base[k//8] ^= 1 << (k%8)
    if edges+i >= CAPACITY-1:
        case = edges+i-(CAPACITY-1)
        assert counts(base,{N})[N] == (edges+i,gates)
        (CONTROLS / f"mask-{case}.bin").write_bytes(base)
        print(f"control {case}: {edges+i} keys, {gates} gates")
