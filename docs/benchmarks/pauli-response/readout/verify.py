"""Check the ladder's joint distribution via PauliPropagation.jl 0.9.2."""

import csv
from pathlib import Path
import subprocess
import sys
import tempfile

import study
from study import np


def run(julia):
    theta = np.array([0.04, -0.065, 0.08, 0.055, -0.075, 0.05, -0.045, -0.07])
    points = [np.zeros(8), theta, -theta, theta * 4]
    prog, _ = study.ladder()
    _, undo, ys, masks, _, mom = study.compile_plan(prog, 8, points)
    assert not undo
    products = [0]
    for m in masks:
        products += [x ^ m for x in products]
    queries = [
        " ".join(("Y" if i in ys else "X") + str(i) for i in range(18) if (m >> i) & 1)
        for m in products[1:]
    ]
    (study.tmp / "queries").write_text("\n".join(queries))
    cmd = [
        julia,
        "--startup-file=no",
        "--threads=1",
        Path(__file__).with_suffix(".jl"),
        study.tmp,
    ]
    output = subprocess.check_output(cmd, text=True)
    peer = np.array(
        [list(map(float, line.split())) for line in output.splitlines()]
    ).reshape(255, 4, 9)
    err = abs(peer - mom[1:])
    assert np.max(err) < 1e-10
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow("binding moments parameters value_error gradient_error".split())
    for i in range(4):
        w.writerow([i, 255, 8, err[:, i, 0].max(), err[:, i, 1:].max()])


if __name__ == "__main__":
    study.exe = sys.argv[1]
    with tempfile.TemporaryDirectory() as tmp:
        study.tmp = Path(tmp)
        run(sys.argv[2])
