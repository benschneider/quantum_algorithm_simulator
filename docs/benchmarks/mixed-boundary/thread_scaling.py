"""Measure native dense, BLAS-threaded blocks and address-threaded blocks."""
import csv
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile

# Historical fixtures set single-thread defaults on import. A numerical worker
# overrides those defaults below before importing NumPy or starting any pool.
from run import HERE, build, fixture, limits, measured


CASES = ((20, 5, 311), (22, 1, 53), (22, 5, 53), (22, 5, 197))
COUNTS = (1, 2, 4, 8)


def block_worker(n, gatefile, addrfile, output, mode, count):
    os.environ.update(limits(count if mode == "blocks" else 1))
    from thread_batch import run_blocks

    ops = Path(gatefile).read_text().splitlines()
    addresses = list(map(int, Path(addrfile).read_text().splitlines()))
    result, plan, evolve, calls, retained = run_blocks(
        n, ops, addresses, count if mode == "address" else 1
    )
    result.astype("<c16", copy=False).tofile(output)
    print(f"{plan+evolve:.6f},{plan:.6f},{evolve:.6f},{calls},{retained}")


def main(dest, wide):
    import numpy as np
    from block_trials import addresses

    fields = ("qubits rounds seed trial method workers total_ms prep_ms eval_ms "
              "process_cpu_per_wall peak_mib contractions cache_payload_bytes "
              "qulacs_error bit_mismatches_vs_single max_abs_vs_single").split()
    with tempfile.TemporaryDirectory() as tmp, dest.open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(fields + (["max_relative_error"] if wide else []))
        folder = Path(tmp)
        native = None if wide else build(folder, HERE / "bulk_handoff.rs", ("num_complex",))
        gates, queries, output = (folder / name for name in ("gates", "queries", "out"))
        for n, rounds, seed in (((100, 5, 53),) if wide else CASES):
            if wide:
                from block_connected import circuit, oracle

                ops, angles = circuit(n)
                rng = random.Random(2598)
                indices = [0, (1 << n) - 1, *(rng.getrandbits(n) for _ in range(254))]
                ref = oracle(n, angles, indices)
                configs = [("blocks", k) for k in COUNTS]
            else:
                depth = len(fixture(n, seed, "terminal"))
                ops = fixture(n, seed, "mixed")[:depth + rounds * (2*n + n//2)]
                indices = addresses(n, 256, "scattered")
                configs = [(m, k) for m in ("affine", "blocks") for k in COUNTS]
            gates.write_text("\n".join(ops))
            queries.write_text("\n".join(map(str, indices)))
            if not wide:
                subprocess.run([sys.executable, HERE / "run.py", "worker", str(n), gates,
                                queries, output], check=True)
                ref = np.fromfile(output, "<c16")
                normal_args = [native, n, gates, depth, "affine", queries, output]
                measured(normal_args, 1)  # Exclude the newly linked binary's first launch.
            assert len(ref) == 256 and np.isfinite(ref).all()
            if wide or (n == 22 and seed == 53):
                configs.extend(("address", k) for k in COUNTS if k > 1)
            for trial in range(1, 4):
                order = configs.copy()
                random.Random(seed + 737 * trial + rounds).shuffle(order)
                trial_rows, values = {}, {}
                for mode, k in order:
                    if mode == "affine":
                        (total, prep, export), cpu, rss = measured(normal_args, k)
                        prep = float(prep) + float(export)
                        evolve = float(total) - prep
                        calls = retained = ""
                    else:
                        args = [sys.executable, __file__, "worker", n, gates, queries, output, mode, k]
                        (total, prep, evolve, calls, retained), cpu, rss = measured(
                            args, k if mode == "blocks" else 1)
                    v = np.fromfile(output, "<c16")
                    assert v.shape == ref.shape
                    err = float(np.max(abs(v-ref)))
                    assert np.isfinite(err) and err < (1e-7 if mode == "affine" else 1e-12)
                    values[mode,k] = v
                    trial_rows[mode,k] = [n, rounds, seed, trial, mode, k, total, prep, evolve,
                                          f"{cpu:.3f}", f"{rss:.3f}", calls, retained, f"{err:.10g}"]
                for (mode,k), row in trial_rows.items():
                    v = values[mode,k]
                    single = values["affine" if mode == "affine" else "blocks",1]
                    changed = (v.view("<u8") != single.view("<u8")).reshape(-1, 2).any(axis=1).sum()
                    row.extend([changed, f"{np.max(abs(v-single)):.10g}"])
                    if wide:
                        assert np.all(abs(ref) > 0)
                        relative = np.max(abs((v-ref)/ref))
                        assert relative < 1e-12
                        row.append(f"{relative:.10g}")
                    writer.writerow(row)
                file.flush()
                print(f"completed {n}q {rounds} rounds seed {seed} trial {trial}", flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["worker"]:
        block_worker(int(sys.argv[2]), *sys.argv[3:7], int(sys.argv[7]))
    else:
        import argparse
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("output", nargs="?", type=Path)
        parser.add_argument("--wide", action="store_true", help="run the connected 100-wire control")
        args = parser.parse_args()
        name = "thread-scaling-wide.csv" if args.wide else "thread-scaling.csv"
        main(args.output or HERE / name, args.wide)
