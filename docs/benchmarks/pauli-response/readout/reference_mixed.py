"""Fresh interleaved circuits with independent parameters per pulse."""

import csv
from pathlib import Path
import sys
import tempfile
import study
from study import np
from reference_design import augment, search


def fixture(n, count, seed):
    lines = study.mixed(n, count, seed).splitlines()
    slot = 0
    for k, line in enumerate(lines):
        if line.startswith("R "):
            lines[k] = f"R {slot} " + line.split(" ", 2)[-1]
            slot += 1
    return "\n".join(lines)


def run(n, count, seed):
    prog = fixture(n, count, seed)
    base = study.compile_plan(prog, count)
    rank0 = np.linalg.matrix_rank(base[4]) if base else -1
    res = search(prog, count, range(n))
    if res is None:
        assert rank0 < count
        return rank0, -1, "", "", ""
    _, _, wires = res
    s = augment(prog, wires)
    _, undo, ys, masks, c, _ = study.compile_plan(s, count)
    post = "\n".join([s, *undo, *(f"D {j}" for j in ys), *(f"H {j}" for j in range(n))])
    ef = es = 0.0
    for a in (np.zeros(count), np.linspace(-0.35, 0.24, count)):
        v = study.state(post, a)
        p = abs(v[0]) ** 2
        dp = 2 * (v[0].conj() * v[1:]).real.T
        ef = max(ef, np.max(abs(study.qfi(study.state(s, a)) - study.cfi(p, dp))))
        if not a.any():
            es = np.max(abs(dp / p[:, None] - study.walsh(masks, n) @ c))
    assert max(es, ef) < 1e-11
    return rank0, np.linalg.matrix_rank(c), len(wires), es, ef


if __name__ == "__main__":
    study.exe = Path(sys.argv[1]).resolve()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n pulses seed original_rank changed_rank added_h max_score_error max_fisher_error".split()
    )
    with tempfile.TemporaryDirectory() as d:
        study.tmp = Path(d)
        for n in (4, 6, 9):
            for count in (3, 6, 10):
                for seed in range(35200, 35216):
                    out.writerow([n, count, seed, *run(n, count, seed)])
