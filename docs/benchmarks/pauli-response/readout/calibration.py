"""Batch design protocol shared by the dense and Qulacs checks."""

from pathlib import Path
import subprocess
import tempfile


def batches(exe, prog, targets, params):
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "g"
        f.write_text(prog)
        lines = subprocess.check_output(
            [exe, f, str(params), "batches", str(targets)], text=True
        ).splitlines()
    groups = []
    for line in lines:
        b, slot, frequency, odd, *rows = line.split()
        if int(b) == len(groups):
            groups.append([])
        groups[int(b)].append(
            (int(slot), float(frequency), bool(int(odd)), list(map(int, rows)))
        )
    return groups
