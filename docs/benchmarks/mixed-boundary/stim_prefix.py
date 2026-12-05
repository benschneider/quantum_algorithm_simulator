"""Compare the unchanged Clifford prefixes of the three 22-wire mixed circuits."""
from itertools import permutations
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from block_trials import addresses
from run import HERE, build, fixture
from terminal_trials import SEEDS, write_rows
from thread_scaling import measured


def stim_worker(gates, queries, output):
    import numpy as np
    import stim

    circuit = stim.Circuit(Path(gates).read_text())
    indices = np.loadtxt(queries, dtype=np.intp)
    start = time.perf_counter_ns()
    sim = stim.TableauSimulator(seed=42)
    sim.do(circuit)
    evolved = time.perf_counter_ns()
    values = sim.state_vector(endian="little")[indices]
    end = time.perf_counter_ns()
    values.astype("<c16").tofile(output)
    print(f"Stim,{(evolved-start)/1e6:.6f},{(end-evolved)/1e6:.6f}")


def compare():
    import numpy as np
    import stim

    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        staged = folder / "staged"
        staged.mkdir()
        compact = build(staged)
        batch = build(folder, HERE / "native_block_lookup.rs", ("rayon",))
        gates, queries, output = (folder / f for f in ("gates", "queries", "amplitudes"))
        queries.write_text("\n".join(map(str, addresses(22, 256, "scattered"))))
        for seed in SEEDS:
            ops = fixture(22, seed, "mixed")
            stop = next(i for i, gate in enumerate(ops) if gate.split()[0] == "T")
            assert (len(ops), stop) == (324, 43)
            try:
                stim.Circuit("\n".join(ops))
            except ValueError as exc:
                assert "T" in str(exc), exc
            else:
                raise AssertionError("Stim accepted the full mixed circuit")
            gates.write_text("\n".join(ops[:stop]))
            subprocess.run([sys.executable, HERE/"run.py", "worker", "22", gates, queries, output],
                           check=True)
            oracle = np.fromfile(output, "<c16")
            assert oracle.size == 256 and np.isclose(oracle[0], 2**-11)
            commands = {"compact": [compact, 22, gates, queries, output],
                        "batch": [batch, 22, gates, queries, output],
                        "stim": [sys.executable, __file__, "worker", gates, queries, output]}
            for trial, order in enumerate(permutations(commands), 1):
                for method in order:
                    output.unlink(missing_ok=True)
                    fields, _, rss = measured(commands[method], 1)
                    assert fields[0] == {"compact":"Stabilizer","batch":"Compact","stim":"Stim"}[method]
                    vals = np.fromfile(output, "<c16")
                    assert vals.shape == oracle.shape
                    error = float(np.max(np.abs(vals-oracle)))
                    assert error < 1e-12, (method, error)
                    stages = list(map(float, fields[1:]))
                    rows.append((seed, stop, len(vals), trial, method,
                                 stages[0] if len(stages) == 2 else "", sum(stages),
                                 f"{rss:.3f}", f"{error:.9g}"))
    write_rows(HERE / "native-block-workers/stim-prefix.csv",
               "seed gates queries trial method evolution_ms total_ms peak_mib max_abs_error", rows)
    print(f"Stim {stim.__version__}; {len(rows)} checked processes")


if __name__ == "__main__":
    if sys.argv[1:] and sys.argv[1] == "worker":
        stim_worker(*sys.argv[2:])
    else:
        compare()
