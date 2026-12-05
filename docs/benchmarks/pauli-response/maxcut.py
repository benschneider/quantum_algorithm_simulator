"""Inspect every rejected five-layer cone from two 4096-wire graphs."""

import csv
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "maxcut"))
from five_sweep import N, DEPTH, P, graph

diagnose = sys.argv[2] in ("profile", "support")
if sys.argv[2] == "support":
    from support import profile, FIELDS
elif diagnose:
    from scopes import profile

    FIELDS = "original_initial temporal_initial basis_order_scope greedy_scope greedy_output_entries".split()
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(
    "seed id multiplicity wires".split() + FIELDS
    if diagnose
    else "seed id multiplicity wires gates rotations active rank free consistent nodes paths plan_ns reason".split()
)
with tempfile.TemporaryDirectory() as tmp:
    edges, params, program = [Path(tmp) / s for s in ("edges", "params", "program")]
    params.write_text(" ".join(map(str, P)))
    for seed in (809, 1259):
        edges.write_text(
            f"{N}\n" + "".join(f"{a} {b}\n" for a, b in graph(N, True, seed))
        )
        cmd = [sys.argv[1], edges, params]
        info = subprocess.check_output([*cmd, "detail"], text=True).splitlines()
        classes = subprocess.check_output([*cmd, "classes"], text=True).splitlines()[1:]
        for j, (status, line) in enumerate(zip(info, classes, strict=True)):
            if int(status.split()[3]) != -1:
                continue
            t = iter(map(int, line.split()))
            count, n, root = next(t), next(t), next(t)
            gates = [str(n), f"Z{root} Z{root + 1}"] + [f"H {i}" for i in range(n)]
            for layer in range(DEPTH):
                for _ in range(next(t)):
                    gates.append(f"R {2 * layer} -1 Z{next(t)} Z{next(t)}")
                for _ in range(next(t)):
                    gates.append(f"R {2 * layer + 1} 2 X{next(t)}")
            assert next(t, None) is None
            if diagnose:
                out.writerow([seed, j, count, n, *profile(gates)])
                continue
            program.write_text("\n".join(gates))
            proc = subprocess.run(
                [sys.argv[2], program, params],
                check=True,
                capture_output=True,
                text=True,
            )
            header = proc.stdout.splitlines()[1]
            out.writerow([seed, j, count, n, *header.split(), proc.stderr.strip()])
