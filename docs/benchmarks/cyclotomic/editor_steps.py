"""Compare two native editor_worker builds. See README for timing boundaries."""
import argparse
import ast
import csv
import os
from pathlib import Path
import subprocess

os.environ.update(RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1", QULACS_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
import numpy as np
from qulacs import QuantumCircuit, QuantumState

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("baseline")
parser.add_argument("optimized")
parser.add_argument("--mixed", action="store_true", help="cycle through T, S, Z and Tdag on the original phase-gate wires")
args = parser.parse_args()
base, optimized = args.baseline, args.optimized
mixed = args.mixed
work = Path("target/phase-editor")
if mixed:
    work = work / "mixed"
work.mkdir(exist_ok=True, parents=True)
fixture = Path("crates/quantsim_core/target/release/examples/cyclotomic_dictionary")
with (work / "trials.csv").open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(["width", "rounds", "seed", "trial", "build", "selection", "ms", "max_abs"])
    for width, depths in [(16, (2, 4, 8)), (21, (2, 4))]:
        for rounds in depths:
            for j, seed in enumerate([53, 103, 197]):
                text = subprocess.check_output([fixture, "ops", str(width), str(rounds), "phase", str(seed)], text=True)
                rows = []
                ref = QuantumCircuit(width)
                end = 1 + 2 * rounds
                phase_count = 0
                add_gate = {"H": ref.add_H_gate, "CX": ref.add_CNOT_gate, "T": ref.add_T_gate,
                            "S": ref.add_S_gate, "Z": ref.add_Z_gate, "Tdag": ref.add_Tdag_gate}
                for index, line in enumerate(text.splitlines()):
                    gate, indices = line.split(" ", 1)
                    wires = ast.literal_eval(indices)
                    if gate == "ZPow":
                        gate = ("T", "S", "Z", "Tdag")[phase_count % 4] if mixed else "T"
                        phase_count += 1
                    add_gate[gate](*wires)
                    step = 0
                    if index >= width:
                        r, k = divmod(index - width, width)
                        step = 1 + 2*r + (k >= (width+1)//2)
                    rows.append((step, gate, *wires))
                gates = ref.get_gate_count()
                ref.add_H_gate(width//2)
                ref.add_CNOT_gate(width//2, 0)
                rows.extend([(end, "H", width//2), (end+1, "CX", width//2, 0)])
                path = work / "steps.ops"
                path.write_text("".join(" ".join(map(str, row))+"\n" for row in rows))
                state = QuantumState(width)
                refs = {}
                start = 0
                for name, stop in [("last-t", gates-width//2), ("last-cx", gates),
                                   ("after-h", gates+1), ("after-cx", gates+2)]:
                    ref.update_quantum_state(state, start, stop)
                    refs[name] = state.get_vector()
                    start = stop
                refs["back"] = refs["last-cx"]
                for trial in range(3):
                    builds = [("before", base), ("after", optimized)]
                    if (j+trial)%2:
                        builds.reverse()
                    for build, exe in builds:
                        env = os.environ.copy()
                        if trial == 0:
                            env["VECTORS"] = str(work)
                        out = subprocess.check_output([exe, str(width), str(path)], env=env, text=True)
                        for line in out.splitlines():
                            name, ms = line.split(",")
                            error = ""
                            if trial == 0:
                                actual = np.fromfile(work / name, dtype="<c8")
                                assert actual.size == 1 << width
                                error = np.max(abs(actual-refs[name]))
                                assert error < 1e-7
                            writer.writerow([width, rounds, seed, trial, build, name, ms, error])
                        f.flush()
