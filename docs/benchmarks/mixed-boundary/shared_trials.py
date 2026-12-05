"""Measure exact batches of 256 amplitudes against the affine-to-dense handoff."""

import argparse
import csv
import random
import subprocess
import sys
import tempfile
from pathlib import Path

from bulk_handoff import measure
from run import HERE, PROBES, build, fixture

import numpy as np


def run_case(folder, worker, n, rounds, seed):
    depth = len(fixture(n, seed, "terminal"))
    gates = fixture(n, seed, "mixed")[: depth + rounds * (2 * n + n // 2)]
    probes = random.Random(737 + n).sample(range(1, 2**n - 1), PROBES - 2)
    addresses = [0, 2**n - 1, *probes]
    gates_file, addr_file, reference = (folder / f for f in ("gates", "addresses", "qulacs"))
    gates_file.write_text("\n".join(gates))
    addr_file.write_text("\n".join(map(str, addresses)))
    subprocess.run(
        [sys.executable, HERE / "run.py", "worker", str(n), gates_file, addr_file, reference],
        check=True,
    )
    expected = np.fromfile(reference, "<c16")
    assert expected.size == PROBES and np.isfinite(expected).all()
    order = ["independent", "shared", "affine"]
    random.Random(n + rounds).shuffle(order)
    for trial in range(1, 4):
        # Each method appears once in each position across three fresh processes.
        order = order[1:] + order[:1]
        outputs = {}
        rows = []
        for pos, method in enumerate(order, start=1):
            dest = folder / f"n{n}-r{rounds}-t{trial}-{method}"
            if method == "affine":
                total, prep, export, rss = measure(
                    [worker, n, gates_file, depth, method, addr_file, dest]
                )
                stages = ("", "", "", "", "", prep, export)
            else:
                total, plan, contract, calls, hits, cache, rss = measure(
                    [sys.executable, HERE / "shared_tensor.py", n, gates_file, addr_file, dest, method]
                )
                stages = (plan, contract, calls, hits, cache, "", "")
            actual = np.fromfile(dest, "<c16")
            assert actual.shape == expected.shape
            err = np.max(np.abs(actual - expected))
            assert np.isfinite(err) and err < (1e-7 if method == "affine" else 1e-12), (n, rounds, method, err)
            outputs[method] = actual
            rows.append((n, rounds, seed, len(gates), PROBES, trial, pos, method, total, rss, *stages, f"{err:.10g}"))
            print(f"{n} wires, {rounds} rounds, seed {seed}, trial {trial}, {method}: {total} ms, {rss} MiB", flush=True)
        disagree = outputs["shared"].view("<u8") != outputs["independent"].view("<u8")
        mismatches = np.count_nonzero(np.any(disagree.reshape(-1, 2), axis=1))
        assert not mismatches, (n, rounds, trial, mismatches)
        for row in rows:
            yield (*row, mismatches if row[7] != "affine" else "")


def main(output):
    columns = ("qubits rounds seed gates addresses trial order method total_ms peak_rss_mib "
               "plan_ms contract_ms contractions cache_hits cache_mib prep_ms export_ms "
               "qulacs_max_abs_error shared_independent_bit_mismatches")
    rows = []
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        worker = build(folder, HERE / "bulk_handoff.rs", ("num_complex",))
        for n, rounds, seed in ((18, 5, 53), (22, 1, 53), (22, 5, 53), (22, 5, 197)):
            rows.extend(run_case(folder, worker, n, rounds, seed))
    with output.open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=HERE / "shared-trials.csv")
    main(parser.parse_args().output)
