"""Compile the three physical settings for the two-rail experiment."""

import ast
import json
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile

import inputs
import study


def search(prog, npar, permitted):
    f = study.tmp / "g"
    f.write_text(prog)
    line = subprocess.check_output(
        [study.exe, f, str(npar), "reference", *map(str, permitted)], text=True
    ).strip()
    if line == "-":
        return None
    ns, trials, wires = line.split(" ", 2)
    return int(ns), int(trials), ast.literal_eval(wires)


def augment(prog, wires):
    lines = prog.splitlines()
    at = next(i for i, s in enumerate(lines) if s.startswith("R "))
    lines[at:at] = [f"H {j}" for j in wires]
    return "\n".join(lines)


def plan(prog):
    _, undo, ys, masks, c, _ = study.compile_plan(prog, 16)
    seq = (
        prog.splitlines()[2:]
        + undo
        + [f"D {i}" for i in ys]
        + [f"H {i}" for i in range(18)]
    )
    return dict(gates=seq, masks=masks, coeff=c.tolist())


def main():
    # The readout compiler synthesizes the inverse prefix.
    prog = "\n".join(inputs.ladder().splitlines()[:-18])
    prep = inputs.schedule(prog, 16)[-1]
    results = [search(prog, 16, range(9, 18)) for _ in range(21)]
    _, trials, wires = results[0]
    assert all((t, w) == (trials, wires) for _, t, w in results)
    print(
        json.dumps(
            dict(
                wires=wires,
                trials=trials,
                median_ns=statistics.median(s[0] for s in results),
                plans=[
                    *(plan(inputs.prepare(prog, w)) for w in prep),
                    plan(augment(prog, wires)),
                ],
            )
        )
    )


if __name__ == "__main__":
    study.exe = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory() as d:
        study.tmp = Path(d)
        main()
